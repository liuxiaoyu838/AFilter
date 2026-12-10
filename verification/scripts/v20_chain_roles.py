"""Validate chain_roles.assign on every archived structure."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import collections
from paths import CHECKED, save
from chain_roles import assign

out={}; how=collections.Counter(); fails=[]
for m,d in CHECKED.items():
    files=sorted(f for f in os.listdir(d) if f.endswith(".pdb"))
    ok=0
    for f in files:
        try:
            ab,ag,h=assign(os.path.join(d,f)); how[h]+=1; ok+=1
        except Exception as e:
            fails.append((f,str(e)))
    out[m]=dict(structures=len(files), assigned=ok)
    print(m, len(files), "structures,", ok, "assigned")
out["how"]=dict(how); out["failures"]=fails[:20]; out["n_failures"]=len(fails)
print("total:", sum(out[m]["structures"] for m in ("vhh","vhvl")),
      "| by method:", dict(how), "| failures:", len(fails))
save("v20_chain_roles.json", out)
