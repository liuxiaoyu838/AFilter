"""S6: properties of the train/validation splits actually used."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, re, collections
from paths import LAST, MATRIX, save

PAIR=re.compile(r"^(.+?_Abseq\d+-\d+---Agseq\d+-\d+)_")
out={}
for m in ("vhh","vhvl"):
    d=os.path.join(LAST,"19_valid")
    sets={}
    for which in ("train","valid"):
        p=os.path.join(d,f"New_{m}_{which}_set.csv")
        if not os.path.exists(p):
            # the training split lives beside the matrix in some trees
            cand=[os.path.join(r,f) for r,_,fs in os.walk(LAST) for f in fs
                  if f==f"New_{m}_{which}_set.csv"]
            p=cand[0] if cand else None
        if p is None: sets[which]=None; continue
        with open(p) as fh: sets[which]=[r for r in csv.DictReader(fh)]
    tr,va=sets["train"],sets["valid"]
    if va is None: out[m]=dict(error="validation split not found"); continue
    def lab(rows): 
        c=collections.Counter(r["output"] for r in rows); return {k:c[k] for k in sorted(c)}
    def pairs(rows):
        s=set()
        for r in rows:
            mm=PAIR.match(r["pdb_id"]); s.add(mm.group(1) if mm else r["pdb_id"])
        return s
    o=dict(valid_rows=len(va), valid_labels=lab(va))
    if tr:
        o.update(train_rows=len(tr), train_labels=lab(tr))
        pt,pv=pairs(tr),pairs(va)
        o["valid_pairs"]=len(pv); o["train_pairs"]=len(pt)
        o["pct_valid_pairs_also_in_train"]=round(100*len(pt&pv)/len(pv),1)
        ids_t={r["pdb_id"] for r in tr}; ids_v={r["pdb_id"] for r in va}
        o["identifiers_in_both"]=len(ids_t&ids_v)
    # composition of the validation positives
    src=collections.Counter()
    for r in va:
        if r["output"]!="1": continue
        i=r["pdb_id"]
        src["experimental" if ("_SAbDab_" in i or "_rcsb_" in i) else "AF3"]+=1
    neg=collections.Counter()
    for r in va:
        if r["output"]!="0": continue
        i=r["pdb_id"]
        neg["experimental" if ("_SAbDab_" in i or "_rcsb_" in i) else "AF3"]+=1
    tot=sum(src.values())
    o["valid_positives_by_source"]=dict(src)
    o["pct_valid_positives_experimental"]=round(100*src["experimental"]/tot,1) if tot else None
    o["valid_negatives_by_source"]=dict(neg)
    out[m]=o
    print(m, o)
save("v10_splits.json", out)
