"""How long the AFilter side actually takes, per conformation."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import time, json, csv
import numpy as np, joblib
from paths import WORK, LAST, VALID, save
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

d=os.path.join(WORK,"struct","vhvl")
files=sorted(f for f in os.listdir(d) if f.endswith(".pdb"))[:60]
t_if=t_sc=0.0; n=0
for f in files:
    p=os.path.join(d,f)
    try:
        t=time.perf_counter(); ab,ag,_=assign(p)
        itf=interface(p)
        for a in ab:
            for g in ag: itf.get_contact_residues(cutoff=6,chain1=a,chain2=g)
        t_if+=time.perf_counter()-t
        t=time.perf_counter(); pose=pyrosetta.pose_from_pdb(p); sfxn(pose)
        t_sc+=time.perf_counter()-t
        n+=1
    except Exception: pass
pkl=os.path.join(LAST,"20_MD","vhvl_best","1","models",
                 "random_forest_model_iteration_92618952_fold_4.pkl")
m=joblib.load(pkl); feats=m["features"]; clf=m["model"]
rows=[r for r in csv.DictReader(open(VALID["vhvl"]))]
X=np.array([[float(r[f]) for f in feats] for r in rows])
t=time.perf_counter()
for _ in range(200): clf.predict_proba(X[:1])
t_rf=(time.perf_counter()-t)/200
out=dict(structures_timed=n,
         interface_detection_s=round(t_if/n,3), rosetta_scoring_s=round(t_sc/n,3),
         total_per_conformation_s=round((t_if+t_sc)/n,3),
         random_forest_call_s=round(t_rf,8),
         per_target_15_conformations_s=round(15*(t_if+t_sc)/n,1),
         pct_of_1h_af3=round(100*15*((t_if+t_sc)/n)/3600,3),
         pct_of_2h_af3=round(100*15*((t_if+t_sc)/n)/7200,3))
print(json.dumps(out,indent=1))
save("v39_overhead.json", out)
