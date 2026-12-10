"""Figure 4B/4C/4D: the independent test set and the NeuroMab application."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, re, collections, statistics
from paths import Z2, save

NUM=re.compile(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?")
def one(s): 
    m=NUM.search(s); return float(m.group()) if m else None

out={}
# ---------------------------------------------------------------- 4B
for tag,sub in (("vhh","vhh_AF3_ML"),("vhvl","vhvl_AF3_ML")):
    base=os.path.join(Z2,"AFilter",sub)
    rows=[]; TP=TN=FP=FN=0
    for d in sorted(os.listdir(base)):
        p=os.path.join(base,d,"Final_Log.csv")
        if not os.path.isdir(os.path.join(base,d)) or not os.path.exists(p): continue
        recs=[r for r in csv.reader(open(p)) if r and r[0].strip()]
        truth=[int(one(r[1])) for r in recs]
        pred =[int(one(r[2])) for r in recs]
        hit=sum(truth); acc=sum(1 for t,q in zip(truth,pred) if t==q)
        for t,q in zip(truth,pred):
            if t==1 and q==1: TP+=1
            elif t==0 and q==0: TN+=1
            elif t==0 and q==1: FP+=1
            else: FN+=1
        rows.append(dict(pdb=d, n=len(recs), af3_hits=hit,
                         af3_hit_pct=round(100*hit/len(recs),1),
                         afilter_correct=acc, afilter_pct=round(100*acc/len(recs),1)))
    n=sum(r["n"] for r in rows); c=sum(r["afilter_correct"] for r in rows)
    out["fig4b_"+tag]=dict(complexes=len(rows), conformations=n,
        overall_correct=c, overall_pct=round(100*c/n,1),
        TP=TP,TN=TN,FP=FP,FN=FN,
        TPR=round(100*TP/(TP+FN),1) if TP+FN else None,
        FPR=round(100*FP/(FP+TN),1) if FP+TN else None,
        FNR=round(100*FN/(TP+FN),1) if TP+FN else None,
        per_complex=rows)
    print(f"4B {tag}: {len(rows)} complexes, {c}/{n} = {round(100*c/n,1)}% | "
          f"TPR {out['fig4b_'+tag]['TPR']} FPR {out['fig4b_'+tag]['FPR']} FNR {out['fig4b_'+tag]['FNR']}")
    for r in rows:
        if r["pdb"] in ("9h39","9cf6"): print("     ", r)

# ---------------------------------------------------------------- 4C / 4D
p=os.path.join(Z2,"input_neuromab","Final_Log.csv")
recs=[r for r in csv.reader(open(p)) if r and r[0].strip()]
prob={r[0].strip(): one(r[-1]) for r in recs}
THR=0.6109
above=[k for k,v in prob.items() if v>THR]
byclone=collections.defaultdict(list)
for k,v in prob.items():
    m=re.match(r"fold_(.+?)_(\d+)_model_(\d+)$",k)
    byclone[m.group(1)].append(v)
keep={c:sum(1 for v in vs if v>THR) for c,vs in byclone.items()}
out["fig4c"]=dict(samples=len(prob), above_threshold=len(above),
                  pct=round(100*len(above)/len(prob),1), threshold=THR,
                  above_at_0609=sum(1 for v in prob.values() if v>0.609),
                  above_at_0611=sum(1 for v in prob.values() if v>0.611),   # the value the manuscript prints
                  clones=len(byclone),
                  clones_with_none=sum(1 for c,k in keep.items() if k==0),
                  retained_histogram=dict(collections.Counter(keep.values())))
ex={}
for c,q in (("k13_31r",0.96),("k65_351",0.73),("k89_34r",0.66)):
    vs=sorted(byclone[c], reverse=True)
    ex[c]=dict(quoted=q, n=len(vs), retained=keep[c],
               lo=round(min(vs),4), hi=round(max(vs),4),
               nearest=[round(v,4) for v in sorted(vs, key=lambda v: abs(v-q))[:2]])
out["fig4d"]=ex
print("4C:", out["fig4c"]["above_threshold"],"/",out["fig4c"]["samples"],
      "=",out["fig4c"]["pct"],"% |",out["fig4c"]["clones"],"clones,",
      out["fig4c"]["clones_with_none"],"with none")
for c,v in ex.items(): print("   4D",c,v)
save("v16_fig4.json", out)
