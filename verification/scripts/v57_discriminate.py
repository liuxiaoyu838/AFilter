"""Can AFilter's signal tell correct from incorrect on other predictors, or not?

v56 showed the AF3-trained classifier does poorly on Boltz-1 and Chai-1. That conflates two
questions which have different answers:

  (a) is the discriminating information present in those structures at all?
  (b) does a decision boundary fitted to AF3's absolute energies land in the right place?

(a) is answered without any training: take the raw interface repulsion as the score and measure
how well it separates correct from incorrect poses within each predictor. (b) is what v56 measured.
"""
import os, sys, csv, json, glob, collections
import numpy as np
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold

W = os.environ.get("XFER_WORK", os.path.join(os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter")), "_xfer", "work"))
TERMS = ["fa_elec","fa_dun","hbond_sr_bb","hbond_lr_bb","hbond_bb_sc","hbond_sc","fa_atr",
         "fa_rep","fa_sol","rama_prepro","p_aa_pp","fa_intra_sol","yhh_planarity",
         "fa_intra_rep","lk_ball_wtd","pro_close","dslf_fa13","omega"]
FEAT = ["Ab_" + t for t in TERMS] + ["Ag_" + t for t in TERMS]

feat = {}
for f in glob.glob(os.path.join(W, "feat", "shard_*.json")):
    feat.update(json.load(open(f))["data"])

rows = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(W, "dockq.csv"))):
    k = "%s|%s|%s|%s" % (r["predictor"], r["modality"], r["target"], r["model"])
    if k not in feat: continue
    rec = feat[k]
    if rec.get("Ab_n", 0) == 0 or rec.get("Ag_n", 0) == 0: continue
    d, i = float(r["dockq"]), float(r["irmsd"])
    lab = 1 if (d > 0.49 and i < 2.0) else (0 if (d <= 0.40 and i >= 2.0) else None)
    if lab is None: continue
    rows[(r["predictor"], r["modality"])].append(
        (lab, rec["Ab_fa_rep"] + rec["Ag_fa_rep"], [rec[c] for c in FEAT], r["target"]))

out = {}
rng = np.random.RandomState(0)
print("(a) raw interface repulsion as the score - no training, no calibration")
print("    plus a model retrained on that predictor's own structures, 5-fold, where possible\n")
for mod in ("vhh", "vhvl"):
    for pred in ("AF3", "Boltz-1", "Chai-1"):
        v = rows.get((pred, mod), [])
        if not v or len(set(x[0] for x in v)) < 2: continue
        y = np.array([x[0] for x in v]); fr = np.array([x[1] for x in v])
        X = np.array([x[2] for x in v]); tg = np.array([x[3] for x in v])
        auc = roc_auc_score(y, -fr)                       # lower repulsion = more likely correct
        uq = sorted(set(tg)); bs = []
        for _ in range(2000):
            pick = rng.choice(len(uq), len(uq))
            sel = np.concatenate([np.where(tg == uq[i])[0] for i in pick])
            if len(set(y[sel])) > 1: bs.append(roc_auc_score(y[sel], -fr[sel]))
        ci = [round(float(np.percentile(bs, 2.5)), 3), round(float(np.percentile(bs, 97.5)), 3)]
        own = None
        # grouped by target: the 5 models of one target are not independent draws
        if y.sum() >= 5 and (y == 0).sum() >= 5 and len(uq) >= 5:
            sc = np.full(len(y), np.nan)
            gi = np.array([uq.index(t) for t in tg])
            for tr, te in GroupKFold(5).split(X, y, groups=gi):
                if len(set(y[tr])) < 2: continue
                sc[te] = RandomForestClassifier(n_estimators=100, max_depth=5,
                                                random_state=0).fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
            m = ~np.isnan(sc)
            if m.sum() > 20 and len(set(y[m])) > 1:
                own = round(float(roc_auc_score(y[m], sc[m])), 3)
        out["%s|%s" % (pred, mod)] = dict(n=len(v), positives=int(y.sum()),
                                          fa_rep_auc=round(float(auc), 3), fa_rep_ci95=ci,
                                          retrained_on_own_auc=own)
        print("  %-8s %-5s n=%4d pos=%3d | fa_rep alone AUC %.3f  CI %-14s | retrained on its own data, targets held out %s"
              % (pred, mod, len(v), int(y.sum()), auc, ci, own))
json.dump(out, open(os.path.join(W, "discriminate.json"), "w"), indent=1)
print("\nwrote", os.path.join(W, "discriminate.json"))
