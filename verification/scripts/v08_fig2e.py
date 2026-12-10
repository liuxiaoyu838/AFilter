"""Figure 2E: interface fa_rep for failed against successful predictions, and the
   single-feature ROC AUCs the panel prints.

   Two-sided, as the manuscript states. An earlier version passed alternative="greater", so the
   reported p values were one-sided, exactly half of these."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, statistics
import numpy as np
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu
from paths import MATRIX, save

out={}
for m,p in MATRIX.items():
    with open(p) as fh: rows=[r for r in csv.DictReader(fh)]
    af3=[r for r in rows if "_AlphaFold3_" in r["pdb_id"]]
    y=np.array([int(r["output"]) for r in af3])
    o={}
    for side in ("Ab","Ag"):
        col=f"{m}_{side}_fa_rep"
        v=np.array([float(r[col]) for r in af3])
        fail=v[y==0]; good=v[y==1]
        # the panel's ROC: high fa_rep marks a failure, so score = -fa_rep for the positive class
        o[side]=dict(
            auc=round(roc_auc_score(y, -v),4),
            median_failed=round(float(np.median(fail)),1),
            median_successful=round(float(np.median(good)),1),
            n_failed=int((y==0).sum()), n_successful=int((y==1).sum()),
            mannwhitney_p=float(mannwhitneyu(fail,good,alternative="two-sided").pvalue),
            rank_biserial=round(2*float(mannwhitneyu(fail,good,alternative="two-sided").statistic)
                                /(len(fail)*len(good))-1, 2))
        print(f"{m} {side}_fa_rep  AUC {o[side]['auc']:.4f}  median failed "
              f"{o[side]['median_failed']} vs successful {o[side]['median_successful']}  "
              f"r={o[side]['rank_biserial']:.2f}  p={o[side]['mannwhitney_p']:.3g}")
    out[m]=o
save("v08_fig2e.json", out)
