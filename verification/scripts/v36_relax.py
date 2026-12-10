"""The archived paired no-relax / relax comparison on the validation sets."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
import numpy as np
from sklearn.metrics import roc_auc_score
from paths import Z2, save

out={}
for m in ("vhh","vhvl"):
    with open(os.path.join(Z2,f"{m}_log.csv")) as fh:
        rows=[r for r in csv.DictReader(fh)]
    o={}
    for tag in ("no_relax","relax"):
        y=np.array([int(r[f"{tag}_y_true"]) for r in rows])
        p=np.array([float(r[f"{tag}_y_proba"]) for r in rows])
        q=np.array([int(r[f"{tag}_y_pred"]) for r in rows])
        o[tag]=dict(n=len(rows),
            accuracy=round(100*float((q==y).mean()),2),
            TPR=round(100*float(((q==1)&(y==1)).sum()/max(1,(y==1).sum())),2),
            FPR=round(100*float(((q==1)&(y==0)).sum()/max(1,(y==0).sum())),2),
            AUC=round(float(roc_auc_score(y,p)),4))
    o["delta_accuracy"]=round(o["relax"]["accuracy"]-o["no_relax"]["accuracy"],2)
    o["delta_AUC"]=round(o["relax"]["AUC"]-o["no_relax"]["AUC"],4)
    out[m]=o
    print(m, "no-relax", o["no_relax"], )
    print("   relax", o["relax"], "| delta acc", o["delta_accuracy"], "delta AUC", o["delta_AUC"])
save("v36_relax.json", out)
