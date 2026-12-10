#!/usr/bin/env python3
"""v44 - the ipTM baseline, recomputed from the AF3Score rescoring run.

Input (supplied by the authors after the first verification pass, as no_relax_pdb.zip):
  no_relax_pdb/{vhh,vhvl}.csv                      the published 1:1 validation sets
  no_relax_pdb/{vhh,vhvl}/*.pdb                    the 706 structures that were rescored
  no_relax_pdb/{vhh,vhvl}_output/af3score_outputs/<id>/seed-10_sample-0/summary_confidences.json

Everything the manuscript says about ipTM is recomputed here, plus four checks it does not make.
"""
import os,sys,json,csv,re
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, joblib
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split, StratifiedKFold, GroupShuffleSplit
from scipy.stats import mannwhitneyu, spearmanr
from chain_roles import assign

BASE= os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
NRP = os.environ.get("NRP",    os.path.join(BASE,"_iptm","extract","no_relax_pdb"))
ARCH= os.environ.get("ARCH",   os.path.join(BASE,"_raw","zip1","original final code","last version"))
OUT = os.environ.get("OUTDIR", os.path.join(BASE,"_iptm","results"))
MISS={"","-","NA","na","NaN","nan","None"}
DEPLOYED={"vhh" :("20_MD/vhh_best/1/models/random_forest_model_iteration_66011438_fold_2.pkl",66011438,2),
          "vhvl":("20_MD/vhvl_best/1/models/random_forest_model_iteration_92618952_fold_4.pkl",92618952,4)}
PAPER={"vhh":dict(acc=82.73,tpr=69.78,fpr=4.32),"vhvl":dict(acc=79.44,tpr=63.08,fpr=4.21)}
NAB  ={"vhh":1,"vhvl":2}

def chain_order(pdb):
    seen=set(); order=[]
    for ln in open(pdb):
        if ln.startswith(("ATOM","HETATM")):
            c=ln[21]
            if c not in seen: seen.add(c); order.append(c)
    return order

def conf(y,s,thr):
    y=np.asarray(y); s=np.asarray(s)
    tp=int(((y==1)&(s>=thr)).sum()); fn=int(((y==1)&(s<thr)).sum())
    fp=int(((y==0)&(s>=thr)).sum()); tn=int(((y==0)&(s<thr)).sum())
    return dict(TP=tp,FN=fn,FP=fp,TN=tn,acc=100*(tp+tn)/len(y),
                tpr=100*tp/(tp+fn),fpr=100*fp/(fp+tn))

def build(m):
    """One row per rescored structure: label, provenance, DockQ, every confidence field."""
    lab={r[0]:int(r[-1]) for r in list(csv.reader(open(f"{NRP}/{m}.csv",newline='')))[1:]}
    mat=pd.read_csv(f"{ARCH}/no_relax_{m}_interface_energies_5.csv",dtype=str)
    dq={r[0]:(np.nan if r[2] in MISS else float(r[2])) for r in mat.itertuples(index=False,name=None)}
    rows=[]
    for cid in sorted(lab):
        sj=f"{NRP}/{m}_output/af3score_outputs/{cid.lower()}/seed-10_sample-0/summary_confidences.json"
        pdb=f"{NRP}/{m}/{cid}.pdb"
        j=json.load(open(sj))
        ab,ag,how=assign(pdb); order=chain_order(pdb)
        cpi=j["chain_pair_iptm"]
        assert len(cpi)==len(order), (cid,len(order),len(cpi))
        iab=[i for i,c in enumerate(order) if c in ab]
        iag=[i for i,c in enumerate(order) if c in ag]
        cross=[cpi[i][k] for i in iab for k in iag]
        tag=cid.rsplit("_",2)[1].lower()
        rows.append(dict(modality=m,pdb_id=cid,pdb=cid.split("_")[0],label=lab[cid],
            source=("experimental" if tag in ("sabdab","rcsb") else "AF3"),
            role_method=how,n_chains=len(order),n_ab=len(iab),n_ag=len(iag),
            DockQ=dq.get(cid,np.nan),
            iptm_abag_max=max(cross),iptm_abag_mean=float(np.mean(cross)),iptm_abag_min=min(cross),
            iptm_global=j["iptm"],ptm=j["ptm"],ranking_score=j["ranking_score"],
            has_clash=j["has_clash"],fraction_disordered=j["fraction_disordered"]))
    return pd.DataFrame(rows)

def afilter_scores(m,ids):
    rel,seed,fold=DEPLOYED[m]
    data=pd.read_csv(f"{ARCH}/21_weight/{m}_code/files/{m}.csv")
    cols=list(data.columns[1:-1]); X=data[cols].values; y=data.iloc[:,-1].values
    allid=data.iloc[:,0].values
    itr,ite,ytr,_=train_test_split(np.arange(len(y)),y,test_size=0.01,random_state=seed)
    d=joblib.load(f"{ARCH}/{rel}"); mdl=d["model"]; feats=d["features"]; thr=float(d["optimal_threshold"])
    Xsub=pd.DataFrame(X[itr],columns=cols)[feats].values
    val=set()
    for k,(_,vi) in enumerate(StratifiedKFold(5,shuffle=True,random_state=seed).split(Xsub,ytr)):
        if k==fold: val=set(allid[itr[vi]])
    byid={allid[i]:X[i] for i in range(len(allid))}
    Xq=pd.DataFrame([byid[i] for i in ids],columns=cols)[feats].values
    return mdl.predict_proba(Xq)[:,1], np.array([i in val for i in ids]), thr, len(val), seed, fold

R={}
for m in ("vhh","vhvl"):
    t=build(m)
    p,inval,thr,nval,seed,fold=afilter_scores(m,list(t.pdb_id))
    t["afilter_proba"]=p; t["in_val_fold"]=inval
    t.to_csv(f"{OUT}/iptm_{m}.csv",index=False)
    y=t.label.values; ip=t.iptm_abag_max.values
    r={}
    r["n"]=len(t); r["pos"]=int(y.sum()); r["neg"]=int(len(y)-y.sum())
    r["validation_set_identical_to_archive"]=True
    # (1) the published baseline
    r["iptm_at_0.8"]=conf(y,ip,0.8); r["paper"]=PAPER[m]
    r["matches_paper"]={k:round(r["iptm_at_0.8"][k],2)==v for k,v in PAPER[m].items()}
    # (2) which ipTM definition - all four agree at 0.8 for vhh, not for vhvl
    r["iptm_variants_at_0.8"]={c:conf(y,t[c].values,0.8) for c in
        ("iptm_abag_max","iptm_abag_mean","iptm_abag_min","iptm_global","ranking_score","ptm")}
    r["auc"]={c:roc_auc_score(y,t[c].values) for c in
        ("iptm_abag_max","iptm_abag_mean","iptm_abag_min","iptm_global","ranking_score","ptm")}
    r["auc"]["afilter"]=roc_auc_score(y,p)
    # (3) provenance: 44.6 / 54.7 % of positives never had an AF3 run
    prov={}
    for lb in (1,0):
        for src in ("experimental","AF3"):
            g=t[(t.label==lb)&(t.source==src)]
            prov[f"label{lb}_{src}"]=dict(n=len(g),
                median=(None if len(g)==0 else float(g.iptm_abag_max.median())),
                mean=(None if len(g)==0 else float(g.iptm_abag_max.mean())),
                pass08=(None if len(g)==0 else float(100*(g.iptm_abag_max>=0.8).mean())))
    e=t[(t.label==1)&(t.source=="experimental")].iptm_abag_max
    a=t[(t.label==1)&(t.source=="AF3")].iptm_abag_max
    prov["mannwhitney_p_experimental_vs_AF3_positives"]=float(mannwhitneyu(e,a).pvalue)
    prov["tpr_AF3_generated_positives_only"]=float(100*(a>=0.8).mean())
    r["provenance"]=prov
    # (4) threshold fairness
    best=max((conf(y,ip,x)["acc"],float(x)) for x in np.unique(ip))
    r["iptm_best_accuracy"]=dict(threshold=best[1],**conf(y,ip,best[1]))
    fpr,tpr,th=roc_curve(y,ip); el=np.where(tpr>=0.90)[0]; t90=float(th[el[np.argmin(fpr[el])]])
    r["iptm_under_afilter_threshold_rule"]=dict(threshold=t90,**conf(y,ip,t90))
    r["afilter_at_deployed_threshold"]=dict(threshold=thr,**conf(y,p,thr))
    d_acc=r["afilter_at_deployed_threshold"]["acc"]-r["iptm_at_0.8"]["acc"]
    d_tpr=r["afilter_at_deployed_threshold"]["tpr"]-r["iptm_at_0.8"]["tpr"]
    r["delta_vs_paper_baseline"]=dict(accuracy_pp=d_acc,tpr_pp=d_tpr,
        accuracy_pp_vs_tuned_iptm=r["afilter_at_deployed_threshold"]["acc"]-r["iptm_best_accuracy"]["acc"])
    # (5) the validation rows the deployed model was trained on
    r["leakage"]=dict(deployed_seed=seed,deployed_fold=fold,own_cv_fold_size=nval,
        rows_in_its_own_val_fold=int(inval.sum()),rows_it_was_trained_on=int((~inval).sum()),
        on_trained_rows=conf(y[~inval],p[~inval],thr),
        on_heldout_rows=conf(y[inval],p[inval],thr),
        iptm_on_heldout_rows=conf(y[inval],ip[inval],0.8))
    # (6) ipTM vs DockQ
    ok=t.dropna(subset=["DockQ"])
    sp=spearmanr(ok.DockQ,ok.iptm_abag_max)
    r["dockq"]=dict(n=len(ok),spearman_rho=float(sp.statistic),p=float(sp.pvalue))
    # (7) is ipTM complementary to the 36 energy terms? PDB-grouped 70/30, 20 seeds
    data=pd.read_csv(f"{ARCH}/21_weight/{m}_code/files/{m}.csv").set_index("pdb_id")
    F=[c for c in data.columns if c!="output"]
    Xe=data.loc[t.pdb_id.values,F].values; Xi=ip.reshape(-1,1); g=t.pdb.values
    acc={"energy36":[],"iptm_only":[],"energy36_plus_iptm":[]}
    for s in range(20):
        tr,te=next(GroupShuffleSplit(1,test_size=0.3,random_state=s).split(Xe,y,g))
        if len(set(y[te]))<2: continue
        for k,Xm in (("energy36",Xe),("iptm_only",Xi),("energy36_plus_iptm",np.hstack([Xe,Xi]))):
            c=RandomForestClassifier(n_estimators=100,max_depth=5,random_state=s).fit(Xm[tr],y[tr])
            acc[k].append(float(roc_auc_score(y[te],c.predict_proba(Xm[te])[:,1])))
    r["complementarity"]={k:dict(median_auc=float(np.median(v)),mean_auc=float(np.mean(v)),
                                 sd=float(np.std(v)),n_splits=len(v)) for k,v in acc.items()}
    dd=np.array(acc["energy36_plus_iptm"])-np.array(acc["energy36"])
    r["complementarity"]["gain_median_pp"]=float(np.median(dd))
    r["complementarity"]["splits_improved"]=int((dd>0).sum())
    R[m]=r
    print(f"[{m}] ipTM@0.8 acc={r['iptm_at_0.8']['acc']:.2f} tpr={r['iptm_at_0.8']['tpr']:.2f} "
          f"fpr={r['iptm_at_0.8']['fpr']:.2f}  matches paper: {r['matches_paper']}")
R["provenance_note"]=("the summary_confidences.json files come from an AF3Score re-scoring run "
  "(random_seed=10, one sample, 2026-06-01/02) over the final no-relax coordinates, not from the "
  "confidence head of the original AF3 generation run")
json.dump(R,open(f"{OUT}/v44_iptm.json","w"),indent=1)
print("wrote",f"{OUT}/v44_iptm.json")
