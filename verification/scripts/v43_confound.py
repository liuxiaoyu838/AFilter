"""The experimental-structure confound, measured.

(a) How separable are experimental structures from correctly docked AF3 models, on the same
    36 features? If that is easy, part of AFilter's reported discrimination is that task.
(b) What does the model score when both the confound and the conformation-level split are
    removed: AF3 predictions only, split grouped by PDB entry.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, re, statistics
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupShuffleSplit, StratifiedKFold, train_test_split
from sklearn.metrics import roc_auc_score, roc_curve
from paths import MATRIX, save

OUTER=10; SEEDS=20
def load(m):
    with open(MATRIX[m]) as fh: rows=[r for r in csv.DictReader(fh)]
    feats=[c for c in rows[0] if c.startswith(f"{m}_Ab_") or c.startswith(f"{m}_Ag_")]
    X=np.array([[float(r[c]) for c in feats] for r in rows])
    y=np.array([int(r["output"]) for r in rows])
    exp=np.array([("_SAbDab_" in r["pdb_id"] or "_rcsb_" in r["pdb_id"]) for r in rows])
    pdb=np.array([r["pdb_id"].split("_")[0] for r in rows])
    return feats,X,y,exp,pdb

def operating(yv, s):
    fpr,tpr,thr=roc_curve(yv,s)
    ok=[i for i in range(len(tpr)) if tpr[i]>=0.90]
    i=min(ok,key=lambda i:fpr[i]) if ok else int(np.argmax(tpr))
    p=(s>thr[i]).astype(int)
    return dict(acc=100*float((p==yv).mean()),
                tpr=100*float(((p==1)&(yv==1)).sum()/max(1,(yv==1).sum())),
                fpr=100*float(((p==1)&(yv==0)).sum()/max(1,(yv==0).sum())),
                auc=float(roc_auc_score(yv,s)))

out={}
for m in ("vhh","vhvl"):
    feats,X,y,exp,pdb=load(m)
    # (a) experimental vs correctly docked AF3
    sel=(exp) | ((~exp)&(y==1))
    ya=exp[sel].astype(int); Xa=X[sel]
    aucs=[]
    for s in range(10):
        tr,te=train_test_split(np.arange(len(ya)),test_size=.3,random_state=s,stratify=ya)
        c=RandomForestClassifier(n_estimators=100,max_depth=5,random_state=s).fit(Xa[tr],ya[tr])
        aucs.append(roc_auc_score(ya[te],c.predict_proba(Xa[te])[:,1]))
    sep=dict(n_experimental=int(exp.sum()), n_correct_af3=int(((~exp)&(y==1)).sum()),
             auc_median=round(float(np.median(aucs)),4))

    # (b) published protocol vs AF3-only grouped
    res={"published":[], "af3_only_grouped":[]}
    af3=~exp
    for o in range(OUTER):
        # published: all rows, conformation-level split
        tr,te=train_test_split(np.arange(len(y)),test_size=.2,random_state=o,stratify=y)
        # balance the validation part 1:1, as pt.py does
        rng=np.random.RandomState(o)
        pos=[i for i in te if y[i]==1]; neg=[i for i in te if y[i]==0]
        k=min(len(pos),len(neg))
        te_b=np.array(sorted(list(rng.choice(pos,k,replace=False))+list(rng.choice(neg,k,replace=False))))
        for s in range(SEEDS):
            c=RandomForestClassifier(n_estimators=100,max_depth=5,random_state=o*1000+s)
            c.fit(X[tr],y[tr])
            res["published"].append(operating(y[te_b], c.predict_proba(X[te_b])[:,1]))
        # AF3 only, grouped by PDB entry
        Xa2,ya2,ga=X[af3],y[af3],pdb[af3]
        gss=GroupShuffleSplit(n_splits=1,test_size=.2,random_state=o)
        tr2,te2=next(gss.split(Xa2,ya2,groups=ga))
        pos=[i for i in te2 if ya2[i]==1]; neg=[i for i in te2 if ya2[i]==0]
        k=min(len(pos),len(neg))
        if k<10: continue
        te2b=np.array(sorted(list(rng.choice(pos,k,replace=False))+list(rng.choice(neg,k,replace=False))))
        for s in range(SEEDS):
            c=RandomForestClassifier(n_estimators=100,max_depth=5,random_state=o*1000+s)
            c.fit(Xa2[tr2],ya2[tr2])
            res["af3_only_grouped"].append(operating(ya2[te2b], c.predict_proba(Xa2[te2b])[:,1]))
    def summ(rs):
        return {k: dict(median=round(statistics.median(r[k] for r in rs),2),
                        p25=round(statistics.quantiles([r[k] for r in rs],n=4)[0],2),
                        p75=round(statistics.quantiles([r[k] for r in rs],n=4)[2],2))
                for k in ("acc","tpr","fpr","auc")}
    out[m]=dict(separability=sep, models=len(res["published"]),
                published=summ(res["published"]),
                af3_only_grouped=summ(res["af3_only_grouped"]))
    print(m, "separability AUC", sep["auc_median"],
          "| published acc", out[m]["published"]["acc"]["median"],
          "auc", out[m]["published"]["auc"]["median"],
          "| clean acc", out[m]["af3_only_grouped"]["acc"]["median"],
          "auc", out[m]["af3_only_grouped"]["auc"]["median"], flush=True)
save("v43_confound.json", out)
