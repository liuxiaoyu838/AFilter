"""S1: strip hydrogens with PyMOL, as 0_remove_H_save_pdb.py does.

    <pymol-env>/bin/python -I s1_strip_h.py <vhh|vhvl> <shard> <nshard>
"""
import sys, os, json
WORK=os.path.join(os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter")),
            "_verify","work")
MOD, SHARD, NSHARD = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
SRC=os.path.join(WORK,"struct",MOD)
DST=os.path.join(WORK,"strip",MOD); os.makedirs(DST, exist_ok=True)
import pymol
pymol.finish_launching(["pymol","-qck"])
from pymol import cmd
files=sorted(f for f in os.listdir(SRC) if f.endswith(".pdb"))
files=[f for i,f in enumerate(files) if i%NSHARD==SHARD]
n=0; errs=[]
for f in files:
    try:
        cmd.delete("all")
        cmd.load(os.path.join(SRC,f), "m")
        cmd.remove("hydrogens")
        cmd.save(os.path.join(DST,f), "m")
        n+=1
    except Exception as e:
        errs.append((f, repr(e)[:160]))
print(json.dumps(dict(modality=MOD, shard=SHARD, stripped=n, errors=errs[:10], n_errors=len(errs))))
