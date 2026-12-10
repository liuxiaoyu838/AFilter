"""S2: rebuild hydrogens with PyRosetta and compare the result to the archived structure.

    <py39>/bin/python -I s2_rebuild_h.py <vhh|vhvl> <shard> <nshard>
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import WORK, RES
import pyrosetta
pyrosetta.init("-mute all", silent=True)

MOD, SHARD, NSHARD = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
ORIG=os.path.join(WORK,"struct",MOD)
STRIP=os.path.join(WORK,"strip",MOD)
OUTD=os.path.join(WORK,"rebuilt",MOD); os.makedirs(OUTD, exist_ok=True)

def atoms(path):
    """{(chain,resi,icode,atomname): (x,y,z)} and the hydrogen count."""
    a={}; nh=0
    for l in open(path):
        if not l.startswith(("ATOM  ","HETATM")): continue
        name=l[12:16].strip(); el=(l[76:78].strip() or name[:1])
        key=(l[21], l[22:26].strip(), l[26], name)
        a[key]=(float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if el=="H": nh+=1
    return a, nh

files=sorted(f for f in os.listdir(STRIP) if f.endswith(".pdb"))
files=[f for i,f in enumerate(files) if i%NSHARD==SHARD]
n=0; identical=0; maxdev=0.0; h_removed=0; h_rebuilt=0; mism=[]; errs=[]
for f in files:
    try:
        pose=pyrosetta.pose_from_pdb(os.path.join(STRIP,f))
        out=os.path.join(OUTD,f); pose.dump_pdb(out)
        a0,h0=atoms(os.path.join(ORIG,f))
        a1,h1=atoms(out)
        heavy0={k:v for k,v in a0.items() if not k[3].startswith("H") and k[3][0] not in "123"}
        heavy1={k:v for k,v in a1.items() if not k[3].startswith("H") and k[3][0] not in "123"}
        same_ids = set(heavy0)==set(heavy1)
        dev=0.0
        for k in set(heavy0)&set(heavy1):
            p,q=heavy0[k],a1[k]
            dev=max(dev, max(abs(p[i]-q[i]) for i in range(3)))
        maxdev=max(maxdev,dev)
        h_removed+=h0; h_rebuilt+=h1
        if same_ids and dev<=0.0005: identical+=1
        else: mism.append((f, len(set(heavy0)^set(heavy1)), round(dev,4)))
        n+=1
        os.remove(out)
    except Exception as e:
        errs.append((f, repr(e)[:160]))
r=dict(modality=MOD, shard=SHARD, structures=n, identical=identical,
       max_heavy_atom_deviation_A=round(maxdev,5),
       hydrogens_in_original=h_removed, hydrogens_rebuilt=h_rebuilt,
       mismatches=mism[:10], n_mismatches=len(mism), errors=errs[:5], n_errors=len(errs))
json.dump(r, open(os.path.join(RES,f"s2_{MOD}_{SHARD}.json"),"w"))
print(json.dumps({k:v for k,v in r.items() if k not in ("mismatches","errors")}))
