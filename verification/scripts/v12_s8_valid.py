"""S8: re-score the selected models on the archived validation split, under scikit-learn 1.0.2."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, joblib, numpy as np, sklearn
from paths import LAST, VALID, save

SEL={"vhh":  os.path.join(LAST,"20_MD","vhh_best","1","models",
               "random_forest_model_iteration_66011438_fold_2.pkl"),
     "vhvl": os.path.join(LAST,"20_MD","vhvl_best","1","models",
               "random_forest_model_iteration_92618952_fold_4.pkl")}
LOG={"vhh": os.path.join(LAST,"20_MD","best_vhh_RF_model_log.csv"),
     "vhvl":os.path.join(LAST,"20_MD","best_vhvl_RF_model_log.csv")}

out={"sklearn":sklearn.__version__}
for m,pkl in SEL.items():
    d=joblib.load(pkl)
    feats=list(d["features"]); thr=float(d["optimal_threshold"]); clf=d["model"]
    with open(VALID[m]) as fh: rows=[r for r in csv.DictReader(fh)]
    X=np.array([[float(r[f]) for f in feats] for r in rows])
    y=np.array([int(r["output"]) for r in rows])
    p=clf.predict_proba(X)[:,1]
    pred=(p>thr).astype(int)
    tp=int(((pred==1)&(y==1)).sum()); tn=int(((pred==0)&(y==0)).sum())
    fp=int(((pred==1)&(y==0)).sum()); fn=int(((pred==0)&(y==1)).sum())
    with open(LOG[m]) as fh: arch=[r for r in csv.DictReader(fh)][0]
    out[m]=dict(n_features=len(feats), features=feats, threshold=thr,
                rows=len(rows), TP=tp, TN=tn, FP=fp, FN=fn,
                accuracy=round(100*(tp+tn)/len(rows),2),
                TPR=round(100*tp/(tp+fn),2), FPR=round(100*fp/(fp+tn),2),
                archived_TN=int(arch["false_count"]), archived_TP=int(arch["true_count"]),
                matches_archive=(tn==int(arch["false_count"]) and tp==int(arch["true_count"])))
    print(m, "acc",out[m]["accuracy"],"TPR",out[m]["TPR"],"FPR",out[m]["FPR"],
          "| TN/TP",tn,tp,"vs archived",arch["false_count"],arch["true_count"],
          "| MATCH" if out[m]["matches_archive"] else "| MISMATCH")
save("v12_s8_valid.json", out)
