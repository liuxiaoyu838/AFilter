"""Figure 2C: recompute the three annotated per-residue fa_rep values."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
from paths import WORK, save
from chain_roles import assign
import pyrosetta
from pyrosetta.rosetta.core.scoring import ScoreFunction
import pyrosetta.rosetta.core.scoring as S
from pdb2sql import interface
pyrosetta.init("-mute all", silent=True)

W=[("fa_elec",1.0),("fa_dun",0.7),("hbond_sr_bb",1.0),("hbond_lr_bb",1.0),("hbond_bb_sc",1.0),
   ("hbond_sc",1.0),("fa_atr",1.0),("fa_rep",0.55),("fa_sol",1.0),("rama_prepro",0.45),
   ("p_aa_pp",0.6),("fa_intra_sol",1.0),("yhh_planarity",0.625),("fa_intra_rep",0.005),
   ("lk_ball_wtd",1.0),("pro_close",1.25),("dslf_fa13",1.25),("omega",0.4)]
sfxn=ScoreFunction()
for n,w in W: sfxn.set_weight(getattr(S,n),w)

CASES=[("vhh","7vnb_Abseq1-118---Agseq119-330_AlphaFold3_5894",{"W99":647.45,"S103":613.45}),
       ("vhvl","8y9t_Abseq1-126---Agseq127-717_AlphaFold3_4567",{"W33":1069.87})]
AA3={"A":"ALA","R":"ARG","N":"ASN","D":"ASP","C":"CYS","Q":"GLN","E":"GLU","G":"GLY","H":"HIS",
     "I":"ILE","L":"LEU","K":"LYS","M":"MET","F":"PHE","P":"PRO","S":"SER","T":"THR","W":"TRP",
     "Y":"TYR","V":"VAL"}
out={}
for mod,name,pub in CASES:
    p=os.path.join(WORK,"struct",mod,name+".pdb")
    ab,ag,_=assign(p)
    itf=interface(p); seen=set(); res=[]
    for a in ab:
        for g in ag:
            c=itf.get_contact_residues(cutoff=6,chain1=a,chain2=g)
            for ch in (a,g):
                for q in c.get(ch,[]):
                    if (q[0],q[1]) not in seen: seen.add((q[0],q[1])); res.append(q)
    pose=pyrosetta.pose_from_pdb(p); sfxn(pose)
    info=pose.pdb_info(); en=pose.energies()
    vals=[]
    for q in res:
        i=info.pdb2pose(chain=str(q[0]),res=int(q[1]))
        if i<=0: continue
        vals.append((round(en.residue_total_energies(i)[S.fa_rep],2), q[0], int(q[1]),
                     pose.residue(i).name3()))
    vals.sort(reverse=True)
    found={}
    for lab,pv in pub.items():
        aa, num = lab[0], int(lab[1:])
        hit=[v for v in vals if v[2]==num and v[3]==AA3.get(aa,"")]
        rank=[k for k,v in enumerate(vals) if v[2]==num and v[3]==AA3.get(aa,"")]
        found[lab]=dict(published=pv, recomputed=(hit[0][0] if hit else None),
                        chain=(hit[0][1] if hit else None),
                        rank_in_interface=(rank[0]+1 if rank else None),
                        exact=(bool(hit) and abs(hit[0][0]-pv)<0.005))
    out[name]=dict(modality=mod, interface_residues=len(vals),
                   top5=[dict(fa_rep=v[0],chain=v[1],resi=v[2],resn=v[3]) for v in vals[:5]],
                   annotations=found)
    print(name)
    for lab,d in found.items():
        print(f"   {lab}: published {d['published']}  recomputed {d['recomputed']}  "
              f"rank {d['rank_in_interface']} of {len(vals)}  {'EXACT' if d['exact'] else 'DIFFERS'}")
save("v38_fig2c.json", out)
