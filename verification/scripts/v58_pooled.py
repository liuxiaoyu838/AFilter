"""Train one model on all three predictors at once - does that fix the transfer problem?

Two different questions, which the same pooled training set answers differently:

  A  pooled, tested on the same three predictors with TARGETS held out
     -> "is a multi-predictor AFilter better than an AF3-only one on these predictors?"
  B  leave-one-predictor-out: train on two, test on the third, targets held out anyway
     -> "does pooling buy predictor-invariance, i.e. would it work on Boltz-2 tomorrow?"

Both are compared against raw interface repulsion, which needs no training at all and is the
score to beat (v57).
"""
import os, csv, json, glob, collections
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
W = os.environ.get("XFER_WORK", os.path.join(ROOT, "_xfer", "work"))
TERMS = ["fa_elec","fa_dun","hbond_sr_bb","hbond_lr_bb","hbond_bb_sc","hbond_sc","fa_atr",
         "fa_rep","fa_sol","rama_prepro","p_aa_pp","fa_intra_sol","yhh_planarity",
         "fa_intra_rep","lk_ball_wtd","pro_close","dslf_fa13","omega"]
FEAT = ["Ab_" + t for t in TERMS] + ["Ag_" + t for t in TERMS]
IR = [FEAT.index("Ab_fa_rep"), FEAT.index("Ag_fa_rep")]
PRED = ("AF3", "Boltz-1", "Chai-1")

feat = {}
for f in glob.glob(os.path.join(W, "feat", "shard_*.json")):
    feat.update(json.load(open(f))["data"])
data = collections.defaultdict(list)
for r in csv.DictReader(open(os.path.join(W, "dockq.csv"))):
    k = "%s|%s|%s|%s" % (r["predictor"], r["modality"], r["target"], r["model"])
    if k not in feat: continue
    rec = feat[k]
    if rec.get("Ab_n", 0) == 0 or rec.get("Ag_n", 0) == 0: continue
    d, i = float(r["dockq"]), float(r["irmsd"])
    lab = 1 if (d > 0.49 and i < 2.0) else (0 if (d <= 0.40 and i >= 2.0) else None)
    if lab is None: continue
    data[r["modality"]].append(dict(p=r["predictor"], y=lab, tgt=r["target"].split("_")[0].lower(),
                                    x=[rec[c] for c in FEAT]))

def auc(y, s):
    return round(float(roc_auc_score(y, s)), 3) if len(set(y)) > 1 else None

out = {}
for mod in ("vhh", "vhvl"):
    R = data[mod]
    X = np.array([r["x"] for r in R]); y = np.array([r["y"] for r in R])
    p = np.array([r["p"] for r in R]); g = np.array([r["tgt"] for r in R])
    uq = sorted(set(g)); gi = np.array([uq.index(t) for t in g])
    sub = {"n": len(R), "positives": int(y.sum()), "targets": len(uq)}

    def zbytarget(M, gg):
        Z = np.empty_like(M)
        for u in set(gg):
            m = gg == u; blk = M[m]
            sd = blk.std(0); sd[sd == 0] = 1.0
            Z[m] = (blk - blk.mean(0)) / sd
        return Z
    # a target's conformations are z-scored together regardless of which predictor made them,
    # which is what a deployed filter could do: it always has the other samples for that target
    Z = zbytarget(X, g)
    VARIANTS = {"pooled_36": X, "pooled_36_z": Z,
                "pooled_fa_rep_only": X[:, IR], "pooled_fa_rep_z": Z[:, IR]}

    # ---- A: pooled training, targets held out -------------------------------------------
    sub["A_pooled"] = {}
    for vname, M in VARIANTS.items():
        sc = np.full(len(y), np.nan)
        for tr, te in GroupKFold(5).split(M, y, groups=gi):
            if len(set(y[tr])) < 2: continue
            sc[te] = RandomForestClassifier(n_estimators=200, max_depth=5,
                                            random_state=0).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        m = ~np.isnan(sc)
        sub["A_pooled"][vname] = {q: auc(y[m & (p == q)], sc[m & (p == q)]) for q in PRED}
        sub["A_pooled"][vname]["all"] = auc(y[m], sc[m])
    sub["fa_rep_alone"] = {q: auc(y[p == q], -(X[p == q][:, IR].sum(1))) for q in PRED}
    sub["fa_rep_alone"]["all"] = auc(y, -(X[:, IR].sum(1)))

    # ---- B: leave one predictor out, targets also split ---------------------------------
    # all three predictors cover the same targets, so the target split has to come first:
    # train on the other predictors' structures for the TRAINING targets only.
    b = {}
    for q in PRED:
        acc = np.full(len(y), np.nan)
        for tr_t, te_t in GroupKFold(5).split(X, y, groups=gi):
            tr_m = np.zeros(len(y), bool); tr_m[tr_t] = True; tr_m &= (p != q)
            te_m = np.zeros(len(y), bool); te_m[te_t] = True; te_m &= (p == q)
            if len(set(y[tr_m])) < 2 or te_m.sum() == 0: continue
            rf = RandomForestClassifier(n_estimators=200, max_depth=5,
                                        random_state=0).fit(X[tr_m], y[tr_m])
            acc[te_m] = rf.predict_proba(X[te_m])[:, 1]
        m = ~np.isnan(acc)
        if m.sum() > 20 and len(set(y[m])) > 1:
            b[q] = dict(n=int(m.sum()), auc=auc(y[m], acc[m]))
    sub["B_leave_one_predictor_out"] = b
    out[mod] = sub

    print("== %s  n=%d, %d positives, %d targets" % (mod, len(R), y.sum(), len(uq)))
    print("   %-26s %s" % ("fa_rep alone (no training)",
          "  ".join("%s %-6s" % (q, sub["fa_rep_alone"][q]) for q in PRED + ("all",))))
    for vname in ("pooled_36", "pooled_36_z", "pooled_fa_rep_only", "pooled_fa_rep_z"):
        print("   A %-24s %s" % (vname,
              "  ".join("%s %-6s" % (q, sub["A_pooled"][vname][q]) for q in PRED + ("all",))))
    print("   %-26s %s" % ("B: leave-one-predictor-out",
          "  ".join("%s %-6s" % (q, b.get(q, {}).get("auc")) for q in PRED)))
json.dump(out, open(os.path.join(W, "pooled.json"), "w"), indent=1)
print("\nwrote", os.path.join(W, "pooled.json"))
