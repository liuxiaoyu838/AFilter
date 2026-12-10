"""S4: which aggregation over chain pairs produces the archived DockQ tables?

The archived nanobody script sums over pairs whose key contains 'A' and divides by the count of
ALL pairs. The antibody script in the archive does not reproduce its own table, so the rule is
recovered here by testing candidates against all 3,000 archived values.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, collections, statistics
from paths import PREV, CHECKED, save
from chain_roles import assign

METRICS=("DockQ","F1","iRMSD","LRMSD")

def archived(tag):
    out={}
    with open(os.path.join(PREV,"6_dockq",f"{tag}_dockq_score")) as fh:
        for line in fh:
            p=line.rstrip("\n").split(";")
            if len(p)<9: continue
            out[p[0][:-5]]={p[i]:float(p[i+1]) for i in (1,3,5,7)}
    return out

def candidates(res, ab, ag):
    """Return {rule: {metric: value}} for each aggregation rule."""
    pairs=list(res.items())
    cross=[(k,v) for k,v in pairs
           if (v.get("chain1") in ab and v.get("chain2") in ag)
           or (v.get("chain1") in ag and v.get("chain2") in ab)]
    withA=[(k,v) for k,v in pairs if "A" in k]
    out={}
    if cross:
        out["mean_cross_pairs"]={m: statistics.mean(v[m] for _,v in cross) for m in METRICS}
    if withA:
        out["sumA_over_allpairs"]={m: sum(v[m] for _,v in withA)/len(pairs) for m in METRICS}
        out["mean_A_pairs"]={m: statistics.mean(v[m] for _,v in withA) for m in METRICS}
    return out

report={}
for tag in ("vhh","vhvl"):
    arch=archived(tag)
    jdir=os.path.join(PREV,"6_dockq",f"{tag}_json")
    sdir=CHECKED[tag]
    hits=collections.Counter(); worst=collections.defaultdict(float)
    npairs=collections.Counter(); n=0; missing=0
    for fn in sorted(os.listdir(jdir)):
        if not fn.endswith(".json"): continue
        key=fn[:-5]
        if key not in arch: missing+=1; continue
        d=json.load(open(os.path.join(jdir,fn)))
        res=d.get("best_result") or {}
        if not res: continue
        pdb=os.path.join(sdir, key+".pdb")
        if not os.path.exists(pdb): missing+=1; continue
        ab,ag,_=assign(pdb)
        n+=1; npairs[len(res)]+=1
        for rule,vals in candidates(res,ab,ag).items():
            ok=all(abs(vals[m]-arch[key][m])<=1e-9*max(1,abs(arch[key][m])) for m in METRICS)
            if ok:
                hits[rule]+=1
                worst[rule]=max(worst[rule], max(abs(vals[m]-arch[key][m]) for m in METRICS))
    report[tag]=dict(predictions=n, missing_or_unmatched=missing,
                     chain_pairs_per_complex=dict(npairs),
                     rule_matches={k:hits[k] for k in sorted(hits)},
                     worst_abs_diff={k:worst[k] for k in sorted(worst)})
    print(tag, "n=",n, "| matches:", dict(hits), "| pairs/complex:", dict(npairs))
save("v15_dockq_aggregate.json", report)
