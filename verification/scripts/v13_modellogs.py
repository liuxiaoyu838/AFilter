"""S8: the full sweep of model evaluations on the validation split."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, statistics
from paths import EVALLOG, save

out={}
for m,p in EVALLOG.items():
    with open(p) as fh:
        rows=[r for r in csv.DictReader(fh)]
    acc=[]
    for r in rows:
        tn=int(r["false_count"]); af=int(r["all_false"])
        tp=int(r["true_count"]);  at=int(r["all_true"])
        acc.append(((tn+tp)/(af+at), tp/at, (af-tn)/af, r["model_path"]))
    acc.sort(key=lambda t:-t[0])
    best=acc[0]
    out[m]=dict(evaluations=len(rows),
                best_accuracy=round(100*best[0],2), best_tpr=round(100*best[1],2),
                best_fpr=round(100*best[2],2), best_model=best[3],
                median_accuracy=round(100*statistics.median(a[0] for a in acc),2),
                mean_accuracy=round(100*statistics.mean(a[0] for a in acc),2),
                p95_accuracy=round(100*sorted(a[0] for a in acc)[int(.95*len(acc))],2))
    print(m, "n=",len(rows), "best acc", out[m]["best_accuracy"],
          "TPR", out[m]["best_tpr"], "FPR", out[m]["best_fpr"],
          "| median", out[m]["median_accuracy"])
print("total evaluations:", sum(v["evaluations"] for v in out.values()))
save("v13_modellogs.json", out)
