"""Is accepting a crystal structure a transferable judgement, or a learned provenance signature?

AFilter accepts experimental structures that ipTM rejects. Two explanations:

  (i)  it scores the structure itself, so its judgement generalises to coordinates from any
       source - a real architectural advantage over a sampler's self-confidence;
  (ii) it was trained on experimental structures and learned what they look like, in which case
       the ability is provenance detection and transfers to nothing in deployment.

The test separates them: train only on AF3 predictions (correct vs incorrect poses), never
showing the model an experimental structure, fix the threshold on held-out AF3 rows, then ask
what it does with experimental structures it has never seen. PDB entries are disjoint throughout.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import roc_curve
from paths import MATRIX, save

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
CONF = os.environ.get("CONFDIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "af3_confidence"))
OUTER = 40

out = {}
for m in ("vhh", "vhvl"):
    rows = list(csv.DictReader(open(MATRIX[m])))
    names = [c for c in rows[0] if c.startswith(f"{m}_Ab_") or c.startswith(f"{m}_Ag_")]
    X   = np.array([[float(r[c]) for c in names] for r in rows])
    y   = np.array([int(r["output"]) for r in rows])
    ids = np.array([r["pdb_id"] for r in rows])
    g   = np.array([i.split("_")[0] for i in ids])
    exp = np.array([("_SAbDab_" in i or "_rcsb_" in i) for i in ids])

    # ipTM's own acceptance rate on experimental structures, for the same comparison
    ipr = {r["pdb_id"]: float(r["iptm_abag_max"])
           for r in csv.DictReader(open(os.path.join(CONF, f"iptm_{m}.csv")))}
    ip_exp = np.array([ipr[i] for i in ids[exp] if i in ipr])

    acc_exp, acc_af3_pos, acc_af3_neg, provenance = [], [], [], []
    for o in range(OUTER):
        gss = GroupShuffleSplit(n_splits=1, test_size=.25, random_state=o)
        tr_i, te_i = next(gss.split(X, y, groups=g))
        tr = tr_i[~exp[tr_i]]                       # AF3 only: the model never sees a crystal
        if len(set(y[tr])) < 2: continue
        # hold a slice of the AF3 training rows out to fix the threshold, as deployment would
        g2 = GroupShuffleSplit(n_splits=1, test_size=.25, random_state=100 + o)
        fit_i, cal_i = next(g2.split(X[tr], y[tr], groups=g[tr]))
        if len(set(y[tr][cal_i])) < 2: continue
        rf = RandomForestClassifier(n_estimators=100, max_depth=5,
                                    random_state=o).fit(X[tr][fit_i], y[tr][fit_i])
        s_cal = rf.predict_proba(X[tr][cal_i])[:, 1]
        fpr, tpr, thr = roc_curve(y[tr][cal_i], s_cal)
        ok = [i for i in range(len(tpr)) if tpr[i] >= 0.90]
        t = thr[min(ok, key=lambda i: fpr[i])] if ok else thr[int(np.argmax(tpr))]

        te_exp = te_i[exp[te_i]]                    # crystal structures, all label 1, unseen
        te_pos = te_i[(~exp[te_i]) & (y[te_i] == 1)]
        te_neg = te_i[(~exp[te_i]) & (y[te_i] == 0)]
        if len(te_exp) < 5 or len(te_pos) < 5 or len(te_neg) < 5: continue
        acc_exp.append(100*float((rf.predict_proba(X[te_exp])[:, 1] > t).mean()))
        acc_af3_pos.append(100*float((rf.predict_proba(X[te_pos])[:, 1] > t).mean()))
        acc_af3_neg.append(100*float((rf.predict_proba(X[te_neg])[:, 1] > t).mean()))

        # and: can a model trained to tell crystal from correct-AF3 do it at all? (provenance)
        sel = np.concatenate([te_exp, te_pos])
        lab = np.concatenate([np.ones(len(te_exp)), np.zeros(len(te_pos))])
        trp = np.concatenate([tr_i[exp[tr_i]], tr_i[(~exp[tr_i]) & (y[tr_i] == 1)]])
        labp = np.concatenate([np.ones(int(exp[tr_i].sum())),
                               np.zeros(int(((~exp[tr_i]) & (y[tr_i] == 1)).sum()))])
        if len(set(labp)) == 2 and len(set(lab)) == 2:
            from sklearn.metrics import roc_auc_score
            pr = RandomForestClassifier(n_estimators=100, max_depth=5,
                                        random_state=o).fit(X[trp], labp)
            provenance.append(roc_auc_score(lab, pr.predict_proba(X[sel])[:, 1]))

    med = lambda v: round(float(np.median(v)), 1)
    out[m] = dict(
        trained_on="AF3 predictions only; no experimental structure ever seen",
        accept_rate_unseen_experimental=med(acc_exp),
        accept_rate_af3_correct=med(acc_af3_pos),
        accept_rate_af3_incorrect=med(acc_af3_neg),
        iptm_accept_rate_experimental_at_0p8=round(100*float((ip_exp > 0.8).mean()), 1),
        n_experimental=int(exp.sum()),
        provenance_auc_median=round(float(np.median(provenance)), 4) if provenance else None,
        splits=len(acc_exp))
    o_ = out[m]
    print("== %s  (AF3-trained model, %d splits)" % (m, o_["splits"]))
    print("   accepts UNSEEN crystal structures : %5.1f%%   <- the question" % o_["accept_rate_unseen_experimental"])
    print("   accepts correct AF3 poses         : %5.1f%%" % o_["accept_rate_af3_correct"])
    print("   accepts incorrect AF3 poses       : %5.1f%%" % o_["accept_rate_af3_incorrect"])
    print("   ipTM accepts crystal @0.8         : %5.1f%%" % o_["iptm_accept_rate_experimental_at_0p8"])
    print("   crystal-vs-correct-AF3 separability AUC: %s" % o_["provenance_auc_median"])

save("v55_transfer.json", out)
