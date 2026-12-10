"""The headline comparison, done on equal terms.

The paper reports AFilter 97.8 / 92.5 % against ipTM 82.7 / 79.4 %. Three things make that
comparison unequal:
  * the evaluation set counts experimental structures as positives, and ipTM was never meant
    to score a crystal structure;
  * the deployed AFilter model was trained on the very rows it is scored on, while ipTM is
    training-free;
  * the fixed 0.8 cutoff is not ipTM's best operating point on this data.

Here both are scored on the same rows - AF3 predictions only - with AFilter retrained for each
split on every available training row whose PDB entry is NOT in the test set, so it keeps its
full training set (no small-sample handicap) while still never seeing the entries it scores.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import roc_auc_score, roc_curve
from paths import MATRIX, save

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
CONF = os.environ.get("CONFDIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "af3_confidence"))
OUTER = 40

def op(yv, s):
    fpr, tpr, thr = roc_curve(yv, s)
    ok = [i for i in range(len(tpr)) if tpr[i] >= 0.90]
    i = min(ok, key=lambda i: fpr[i]) if ok else int(np.argmax(tpr))
    p = (s > thr[i]).astype(int)
    return (100*float((p == yv).mean()),
            100*float(((p == 1) & (yv == 1)).sum()/max(1, (yv == 1).sum())),
            100*float(((p == 1) & (yv == 0)).sum()/max(1, (yv == 0).sum())))

out = {}
for m in ("vhh", "vhvl"):
    allrows = list(csv.DictReader(open(MATRIX[m])))
    names = [c for c in allrows[0] if c.startswith(f"{m}_Ab_") or c.startswith(f"{m}_Ag_")]
    Xa  = np.array([[float(r[c]) for c in names] for r in allrows])
    ya  = np.array([int(r["output"]) for r in allrows])
    ida = np.array([r["pdb_id"] for r in allrows])
    ga  = np.array([i.split("_")[0] for i in ida])
    expa = np.array([("_SAbDab_" in i or "_rcsb_" in i) for i in ida])
    pos = {i: k for k, i in enumerate(ida)}

    rows = [r for r in csv.DictReader(open(os.path.join(CONF, f"iptm_{m}.csv")))
            if r["afilter_proba"] and r["source"] != "experimental" and r["pdb_id"] in pos]
    idx = np.array([pos[r["pdb_id"]] for r in rows])
    y   = ya[idx]
    g   = np.array([r["pdb"] for r in rows])
    ip  = np.array([float(r["iptm_abag_max"]) for r in rows])
    dep = np.array([float(r["afilter_proba"]) for r in rows])
    # every confidence AF3 emits, on exactly the same rows and the same splits
    CONFS = {"iptm_abag_max": 1, "iptm_abag_mean": 1, "iptm_global": 1, "ptm": 1,
             "ranking_score": 1, "fraction_disordered": -1, "has_clash": -1}
    conf = {k: sgn * np.array([float(r[k]) for r in rows]) for k, sgn in CONFS.items()}

    keys = (("afilter_deployed", "afilter_full_train", "afilter_af3_train", "combined")
            + tuple(CONFS))
    res = {k: {"auc": [], "acc": [], "tpr": [], "fpr": []} for k in keys}
    ntr = []
    for o in range(OUTER):
        _, te = next(GroupShuffleSplit(n_splits=1, test_size=.3, random_state=o)
                     .split(np.zeros((len(y), 1)), y, groups=g))
        held = set(g[te])
        if len(set(y[te])) < 2: continue
        trn_all = np.where(~np.isin(ga, list(held)))[0]            # every row, entries disjoint
        trn_af3 = trn_all[~expa[trn_all]]                          # and without experimentals
        ntr.append((len(trn_all), len(trn_af3)))
        Xte = Xa[idx[te]]
        scores = {"afilter_deployed": dep[te]}
        scores.update({k: v[te] for k, v in conf.items()})
        for tag, trn in (("afilter_full_train", trn_all), ("afilter_af3_train", trn_af3)):
            if len(set(ya[trn])) < 2: continue
            rf = RandomForestClassifier(n_estimators=100, max_depth=5,
                                        random_state=o).fit(Xa[trn], ya[trn])
            scores[tag] = rf.predict_proba(Xte)[:, 1]
        if "afilter_full_train" in scores:
            rf = RandomForestClassifier(n_estimators=100, max_depth=5,
                                        random_state=o).fit(Xa[trn_all], ya[trn_all])
            in_conf = {r["pdb_id"]: float(r["iptm_abag_max"])
                       for r in csv.DictReader(open(os.path.join(CONF, f"iptm_{m}.csv")))
                       if r["afilter_proba"]}
            ti = np.array([j for j in trn_all if ida[j] in in_conf])
            if len(ti) > 20 and len(set(ya[ti])) == 2:
                Ztr = np.column_stack([rf.predict_proba(Xa[ti])[:, 1],
                                       [in_conf[ida[j]] for j in ti]])
                lr = LogisticRegression(max_iter=1000).fit(Ztr, ya[ti])
                scores["combined"] = lr.predict_proba(
                    np.column_stack([scores["afilter_full_train"], ip[te]]))[:, 1]
        for k, s in scores.items():
            a, t, f = op(y[te], s)
            res[k]["auc"].append(roc_auc_score(y[te], s))
            res[k]["acc"].append(a); res[k]["tpr"].append(t); res[k]["fpr"].append(f)

    summ = {k: {q: round(float(np.median(v[q])), 4 if q == "auc" else 2) for q in v}
            for k, v in res.items() if v["auc"]}
    p8 = (ip > 0.8).astype(int)
    summ["iptm_at_0.8_fixed"] = dict(
        acc=round(100*float((p8 == y).mean()), 2),
        tpr=round(100*float(((p8 == 1) & (y == 1)).sum()/max(1, (y == 1).sum())), 2),
        fpr=round(100*float(((p8 == 1) & (y == 0)).sum()/max(1, (y == 0).sum())), 2))
    summ["n_test_pool"] = len(rows); summ["n_entries"] = len(set(g))
    summ["train_rows_median"] = [int(np.median([a for a, _ in ntr])),
                                 int(np.median([b for _, b in ntr]))]
    out[m] = summ
    print("== %s  AF3 predictions only: %d rows / %d PDB entries; training rows per split "
          "%d (all) / %d (AF3 only)" % (m, len(rows), len(set(g)),
                                        summ["train_rows_median"][0], summ["train_rows_median"][1]))
    for k in keys:
        if k not in summ: continue
        d = summ[k]
        print("   %-20s AUC %.4f   acc %5.2f  TPR %5.2f  FPR %5.2f"
              % (k, d["auc"], d["acc"], d["tpr"], d["fpr"]))
    d = summ["iptm_at_0.8_fixed"]
    print("   %-20s %14s acc %5.2f  TPR %5.2f  FPR %5.2f"
          % ("ipTM @0.8 fixed", "(no training)", d["acc"], d["tpr"], d["fpr"]))

save("v53_headline.json", out)
