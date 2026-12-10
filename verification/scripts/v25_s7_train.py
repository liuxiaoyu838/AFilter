"""S7: re-run the archived training script for the three selected seeds and compare
   the per-fold AUC, threshold, TPR and FPR to the archived logs, digit for digit."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import re, numpy as np, pandas as pd, sklearn
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split, StratifiedKFold
from sklearn.metrics import roc_curve, auc
from paths import LAST, save

RUNS=[("vhh",  76289659, "18_training/RandomForest/vhh_best/1/76289659_data_analysis.csv"),
      ("vhh",  66011438, "18_training/RandomForest/vhh_best/2/66011438_data_analysis.csv"),
      ("vhvl", 92618952, "18_training/RandomForest/vhvl_best/1/92618952_data_analysis.csv")]
LINE=re.compile(r"Fold (\d+) AUC: ([\d.]+)%, Threshold: ([\d.]+), TPR: ([\d.]+)%, FPR: ([\d.]+)%")

def rerun(mod, seed):
    train=os.path.join(LAST,"18_training","RandomForest",f"{mod}_code","files",f"New_{mod}_train_set.csv")
    data=pd.read_csv(train)
    X=data.iloc[:,1:-1].values; y=data.iloc[:,-1].values
    X_tr,_X_te,y_tr,_y_te=train_test_split(X,y,test_size=0.2,random_state=seed)
    cols=data.columns[1:-1].tolist()
    m=RandomForestClassifier(n_estimators=100,max_depth=5,random_state=seed,class_weight={1:1})
    m.fit(X_tr,y_tr)
    order=sorted(zip(cols,m.feature_importances_), key=lambda t:t[1], reverse=True)[:10]
    sel=[n for n,_ in order]
    Xs=pd.DataFrame(X_tr,columns=cols)[sel].values
    skf=StratifiedKFold(n_splits=5,shuffle=True,random_state=seed)
    res=[]
    for tr,va in skf.split(Xs,y_tr):
        f=RandomForestClassifier(n_estimators=100,max_depth=5,random_state=seed,class_weight={1:1})
        f.fit(Xs[tr],y_tr[tr])
        s=f.predict_proba(Xs[va])[:,1]
        fpr,tpr,thr=roc_curve(y_tr[va],s)
        a=auc(fpr,tpr)
        ok=[i for i in range(len(tpr)) if tpr[i]>=0.90]
        i=min(ok,key=lambda i:fpr[i])
        res.append((a*100, thr[i], tpr[i]*100, fpr[i]*100))
    return sel,res

out={"sklearn":sklearn.__version__,"runs":[]}
allok=True
for mod,seed,rel in RUNS:
    sel,res=rerun(mod,seed)
    arch=[]
    for l in open(os.path.join(LAST,rel)):
        m=LINE.search(l)
        if m: arch.append(tuple(float(x) for x in m.groups()[1:]))
    comp=[]
    for k,(mine,a) in enumerate(zip(res,arch)):
        same=all(f"{mine[i]:.2f}"==f"{a[i]:.2f}" for i in (0,2,3)) and f"{mine[1]:.2f}"==f"{a[1]:.2f}"
        allok &= same
        comp.append(dict(fold=k+1,
                         mine=[round(v,4) for v in mine], archived=list(a), identical=same))
    out["runs"].append(dict(modality=mod, seed=seed, top10=sel, folds=comp,
                            all_folds_identical=all(c["identical"] for c in comp)))
    print(f"{mod} seed {seed}: folds identical = {all(c['identical'] for c in comp)}")
    for c in comp:
        print(f"   fold {c['fold']}  mine AUC {c['mine'][0]:.2f}% thr {c['mine'][1]:.2f} "
              f"TPR {c['mine'][2]:.2f}% FPR {c['mine'][3]:.2f}%   "
              f"archived {c['archived'][0]:.2f}% {c['archived'][1]:.2f} "
              f"{c['archived'][2]:.2f}% {c['archived'][3]:.2f}%   {'OK' if c['identical'] else 'DIFF'}")
out["bit_exact"]=allok
print("bit-exact overall:", allok)
save("v25_s7_train.json", out)
