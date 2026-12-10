"""S5: compare the recomputed interface energies to the archived per-term tables."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, glob, csv
from paths import LAST, RES, TERMS, save

out={}
for m in ("vhh","vhvl"):
    mine={}
    shards=sorted(glob.glob(os.path.join(RES,f"s5_{m}_*.json")))
    errs=[]; secs=0.0; nstruct=0
    for s in shards:
        d=json.load(open(s)); mine.update(d["data"]); errs+=d["errors"]
        secs+=d["seconds"]; nstruct+=d["done"]
    # archived
    arch={}
    edir=os.path.join(LAST,"8_data_analysis",m,f"{m}_energies")
    for side in ("Ab","Ag"):
        for t in TERMS:
            with open(os.path.join(edir,f"{m}_{side}_{t}.csv")) as fh:
                for row in csv.reader(fh):
                    if len(row)<5: continue
                    arch.setdefault(row[0],{})[f"{side}_{t}"]=(float(row[2]), float(row[4]))
    n=0; worst_avg=0.0; worst_tot=0.0; miss=0; bad=[]
    for k, rec in mine.items():
        a=arch.get(k)
        if a is None: miss+=1; continue
        for col,(av,to) in a.items():
            r=rec.get(col)
            if r is None: continue
            da=abs(r["avg"]-av); dt=abs(r["total"]-to); n+=1
            if da>worst_avg: worst_avg=da
            if dt>worst_tot: worst_tot=dt
            if dt>1e-6 and len(bad)<10: bad.append((k,col,r["total"],to))
    out[m]=dict(structures_recomputed=nstruct, values_compared=n,
                worst_abs_diff_avg=worst_avg, worst_abs_diff_total=worst_tot,
                structures_not_in_archive=miss, failures=len(errs),
                failure_examples=errs[:5], disagreements=bad,
                seconds_total=round(secs,1),
                seconds_per_structure=round(secs/max(1,nstruct),3))
    print(f"{m}: {nstruct} structures, {n} values compared, "
          f"worst |diff| avg {worst_avg:.2e} total {worst_tot:.2e}, "
          f"{len(errs)} failures, {secs/max(1,nstruct):.2f}s per structure")
print("total values compared:", sum(v["values_compared"] for v in out.values()))
save("v37_s5_compare.json", out)
