"""Figure 2B: feature importance over the 500 archived training replicates."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, statistics
from paths import LAST, save

out={}
for m in ("vhh","vhvl"):
    p=os.path.join(LAST,"21_weight",f"{m}_code","files",f"{m}_log.csv")
    with open(p) as fh:
        rows=[l.rstrip("\n").rstrip(",").split(",") for l in fh if l.strip()]
    hdr=rows[0]; data=rows[1:]
    assert all(len(r)==len(hdr) for r in data), "ragged importance matrix"
    cols={h:[float(r[i]) for r in data] for i,h in enumerate(hdr)}
    rank=sorted(cols.items(), key=lambda kv:-statistics.mean(kv[1]))
    out[m]=dict(runs=len(data), features=len(hdr),
                ranking=[dict(rank=i+1, feature=k.replace(m+"_",""),
                              mean=round(statistics.mean(v),4),
                              median=round(statistics.median(v),4),
                              p25=round(statistics.quantiles(v,n=4)[0],4),
                              p75=round(statistics.quantiles(v,n=4)[2],4))
                         for i,(k,v) in enumerate(rank)])
    pos={d["feature"]:d["rank"] for d in out[m]["ranking"]}
    out[m]["named_in_text"]={f:pos[f] for f in ("Ab_rama_prepro","Ag_rama_prepro","Ab_fa_elec","Ag_fa_elec")}
    print(m, "runs",len(data), "top5",[(d["rank"],d["feature"],d["mean"]) for d in out[m]["ranking"][:5]])
    print("   ranks of the terms the Results names:", out[m]["named_in_text"])
save("v05_importance.json", out)
