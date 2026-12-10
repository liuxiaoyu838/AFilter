"""Merge the S1+S2 round-trip shards."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, glob
from paths import RES, save
out={}
for m in ("vhh","vhvl"):
    n=ident=h0=h1=0; dev=0.0; mism=[]; errs=0
    for s in sorted(glob.glob(os.path.join(RES,f"s2_{m}_*.json"))):
        d=json.load(open(s))
        n+=d["structures"]; ident+=d["identical"]; h0+=d["hydrogens_in_original"]
        h1+=d["hydrogens_rebuilt"]; dev=max(dev,d["max_heavy_atom_deviation_A"])
        mism+=d["mismatches"]; errs+=d["n_errors"]
    out[m]=dict(structures=n, identical=ident, pct_identical=round(100*ident/max(1,n),2),
                max_heavy_atom_deviation_A=dev, hydrogens_removed=h0, hydrogens_rebuilt=h1,
                mismatches=mism[:10], n_mismatches=len(mism), errors=errs)
    print(m, out[m]["structures"], "structures,", out[m]["identical"], "identical",
          f"({out[m]['pct_identical']}%), max deviation {dev} A,",
          f"{h0} hydrogens removed / {h1} rebuilt, {errs} failures")
print("total:", sum(out[m]["structures"] for m in out),
      "| hydrogens:", sum(out[m]["hydrogens_removed"] for m in out))
save("v22_s2_roundtrip.json", out)
