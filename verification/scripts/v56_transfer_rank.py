"""Does the criterion transfer if the absolute scale is taken out?

The per-predictor fa_rep distributions sit at very different absolute values, so a boundary
learned on AF3's scale misplaces every other predictor. But the real use is "pick the best of the
N conformations sampled for this target", which only needs the ordering within a target.

Three scorers, each ranking the models of one target against each other:
  AFilter raw        - the AF3-trained model's probability
  AFilter z          - the same features z-scored within the target before scoring
  ipTM               - that predictor's own confidence
Reported as top-1 accuracy (is the highest-ranked model correct, among targets that have at least
one correct model) and as AUC computed within targets.
"""
import sys, os, csv, json, glob, re, collections
import numpy as np

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
WORKDIR = os.environ.get("XFER_WORK", os.path.join(ROOT, "_xfer", "work"))

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import MATRIX
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score

W = WORKDIR
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "_transfer_rows.py")).read())

out = {}
for mod in ("vhh", "vhvl"):
    tr = list(csv.DictReader(open(MATRIX[mod])))
    names = [c for c in tr[0] if c.startswith(mod + "_Ab_") or c.startswith(mod + "_Ag_")]
    order = [names[[n[len(mod)+1:] for n in names].index(f)] for f in FEAT]
    archive = {r["pdb_id"].split("_")[0].lower() for r in tr}
    keep = [r for r in tr if not ("_SAbDab_" in r["pdb_id"] or "_rcsb_" in r["pdb_id"])]
    Xtr = np.array([[float(r[c]) for c in order] for r in keep])
    ytr = np.array([int(r["output"]) for r in keep])
    gtr = np.array([r["pdb_id"].split("_")[0] for r in keep])
    rf = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=0).fit(Xtr, ytr)
    # z-scored variant: train on features standardised within each PDB entry
    def zrows(X, g):
        Z = np.empty_like(X)
        for u in set(g):
            m = g == u; blk = X[m]
            sd = blk.std(0); sd[sd == 0] = 1.0
            Z[m] = (blk - blk.mean(0)) / sd
        return Z
    rfz = RandomForestClassifier(n_estimators=100, max_depth=5,
                                 random_state=0).fit(zrows(Xtr, gtr), ytr)
    sub = {}
    for pred in ("AF3", "Boltz-1", "Chai-1"):
        R = [r for r in ROWS if r["mod"] == mod and r["pred"] == pred
             and r["tgt"].split("_")[0].lower() not in archive]
        if not R: continue
        by = collections.defaultdict(list)
        for r in R: by[r["tgt"]].append(r)
        usable = {t: v for t, v in by.items() if any(x["y"] for x in v) and len(v) > 1}
        res = collections.defaultdict(list); hits = collections.Counter(); ntgt = 0
        for t, v in usable.items():
            X = np.array([x["x"] for x in v]); y = np.array([x["y"] for x in v])
            ip = np.array([x["iptm"] if x["iptm"] is not None else np.nan for x in v])
            sd = X.std(0); sd[sd == 0] = 1.0
            s = {"afilter_raw": rf.predict_proba(X)[:, 1],
                 "afilter_z":   rfz.predict_proba((X - X.mean(0)) / sd)[:, 1],
                 "iptm":        ip}
            ntgt += 1
            for k, sc in s.items():
                if np.isnan(sc).any(): continue
                hits[k] += int(y[int(np.argmax(sc))] == 1)
                if len(set(y)) > 1: res[k].append(roc_auc_score(y, sc))
        sub[pred] = {"targets": ntgt,
                     **{k: dict(top1=round(100.0 * hits[k] / max(ntgt, 1), 1),
                                within_target_auc=round(float(np.mean(res[k])), 3) if res[k] else None)
                        for k in ("afilter_raw", "afilter_z", "iptm")}}
        d = sub[pred]
        print("  %-8s %-5s targets=%2d | top-1: AFilter %5.1f%%  AFilter-z %5.1f%%  ipTM %5.1f%%"
              " | within-target AUC: %-5s %-5s %s"
              % (pred, mod, d["targets"], d["afilter_raw"]["top1"], d["afilter_z"]["top1"],
                 d["iptm"]["top1"], d["afilter_raw"]["within_target_auc"],
                 d["afilter_z"]["within_target_auc"], d["iptm"]["within_target_auc"]))
    out[mod] = sub
json.dump(out, open(os.path.join(W, "rank.json"), "w"), indent=1)
print("wrote", os.path.join(W, "rank.json"))
