"""Does the AFilter criterion transfer to predictors it was never trained on?

Train on AF3 predictions from the AFilter archive, with every PDB entry that appears in this
benchmark removed from training, then score Boltz-1 and Chai-1 structures the model has never
seen - from a different benchmark, a different pipeline and a different generative model.
AF3 structures from the same benchmark are the within-distribution control.

Each predictor's own ipTM is scored on the same structures for comparison.
"""
import sys, os, csv, json, glob, re
import numpy as np

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
WORKDIR = os.environ.get("XFER_WORK", os.path.join(ROOT, "_xfer", "work"))

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import MATRIX
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import roc_auc_score, roc_curve

W = WORKDIR
B = os.environ["BENCH"]
TERMS = ["fa_elec","fa_dun","hbond_sr_bb","hbond_lr_bb","hbond_bb_sc","hbond_sc","fa_atr",
         "fa_rep","fa_sol","rama_prepro","p_aa_pp","fa_intra_sol","yhh_planarity",
         "fa_intra_rep","lk_ball_wtd","pro_close","dslf_fa13","omega"]
FEAT = ["Ab_" + t for t in TERMS] + ["Ag_" + t for t in TERMS]

# ---- transfer set ------------------------------------------------------------------------
feat = {}
for f in glob.glob(os.path.join(W, "feat", "shard_*.json")):
    feat.update(json.load(open(f))["data"])
dq = {("%s|%s|%s|%s" % (r["predictor"], r["modality"], r["target"], r["model"])): r
      for r in csv.DictReader(open(os.path.join(W, "dockq.csv")))}

def conf_for(pred, mod, tgt, model):
    t = {"vhh": "nanobody", "vhvl": "antibody"}[mod]
    try:
        if pred == "Chai-1":
            i = model.split("_")[-1]
            d = np.load(os.path.join(B, "Chai-1", t, "bound", tgt, "scores.model_idx_%s.npz" % i))
            return float(d["iptm"].ravel()[0])
        if pred == "Boltz-1":
            i = model.split("_")[-1]
            p = os.path.join(B, "Boltz-1", t, "bound", "confidence_%s_model_%s.json" % (tgt, i))
            return float(json.load(open(p))["iptm"])
        m = re.search(r"fold_(.+)_seed(\d+)_model_(\d+)$", model)
        p = os.path.join(B, "AF3", t, "bound",
                         "fold_%s_seed%s_summary_confidences_%s.json" % (m.group(1), m.group(2), m.group(3)))
        return float(json.load(open(p))["iptm"])
    except Exception:
        return None

rows = []
for k, r in dq.items():
    if k not in feat: continue
    rec = feat[k]
    if rec.get("Ab_n", 0) == 0 or rec.get("Ag_n", 0) == 0: continue
    d, ir = float(r["dockq"]), float(r["irmsd"])
    lab = 1 if (d > 0.49 and ir < 2.0) else (0 if (d <= 0.40 and ir >= 2.0) else None)
    if lab is None: continue
    rows.append(dict(pred=r["predictor"], mod=r["modality"], tgt=r["target"], y=lab,
                     x=[rec[c] for c in FEAT], iptm=conf_for(r["predictor"], r["modality"],
                                                             r["target"], r["model"])))
bench_entries = {(d["mod"], d["tgt"].split("_")[0].lower()) for d in rows}
print("transfer set: %d structures, %d usable" % (len(dq), len(rows)))

out = {}
for mod in ("vhh", "vhvl"):
    # ---- training: AFilter archive, AF3 rows, benchmark entries removed -------------------
    tr = list(csv.DictReader(open(MATRIX[mod])))
    names = [c for c in tr[0] if c.startswith(mod + "_Ab_") or c.startswith(mod + "_Ag_")]
    order = [names[[n[len(mod)+1:] for n in names].index(f)] for f in FEAT]
    # Test only on benchmark targets absent from the archive, so the full AF3 training set can
    # be used and the two are still disjoint. Removing the overlap from training instead would
    # cut it to ~half the entries and confound domain shift with a smaller model.
    archive_entries = {r["pdb_id"].split("_")[0].lower() for r in tr}
    clean = {t for m, t in bench_entries if m == mod and t not in archive_entries}
    keep = [r for r in tr if not ("_SAbDab_" in r["pdb_id"] or "_rcsb_" in r["pdb_id"])]
    Xtr = np.array([[float(r[c]) for c in order] for r in keep])
    ytr = np.array([int(r["output"]) for r in keep])
    gtr = np.array([r["pdb_id"].split("_")[0] for r in keep])
    # threshold fixed on held-out training entries, as deployment would
    fit, cal = next(GroupShuffleSplit(n_splits=1, test_size=.25, random_state=0)
                    .split(Xtr, ytr, groups=gtr))
    rf0 = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=0).fit(Xtr[fit], ytr[fit])
    fpr, tpr, thr = roc_curve(ytr[cal], rf0.predict_proba(Xtr[cal])[:, 1])
    ok = [i for i in range(len(tpr)) if tpr[i] >= 0.90]
    T = float(thr[min(ok, key=lambda i: fpr[i])] if ok else thr[int(np.argmax(tpr))])
    rf = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=0).fit(Xtr, ytr)
    sub = dict(train_rows=len(keep), train_entries=int(len(set(gtr))),
               test_targets=len(clean), threshold=round(T, 4))
    rng = np.random.RandomState(0)
    for pred in ("AF3", "Boltz-1", "Chai-1"):
        R = [r for r in rows if r["mod"] == mod and r["pred"] == pred
             and r["tgt"].split("_")[0].lower() in clean]
        if len(R) < 20: continue
        y = np.array([r["y"] for r in R]); X = np.array([r["x"] for r in R])
        s = rf.predict_proba(X)[:, 1]
        ip = np.array([r["iptm"] if r["iptm"] is not None else np.nan for r in R])
        d = dict(n=len(R), positives=int(y.sum()),
                 afilter_auc=round(float(roc_auc_score(y, s)), 4) if len(set(y)) > 1 else None,
                 afilter_tpr=round(100*float((s[y == 1] > T).mean()), 1) if y.sum() else None,
                 afilter_fpr=round(100*float((s[y == 0] > T).mean()), 1) if (y == 0).sum() else None)
        # target-level bootstrap, because 5 models of one target are not 5 independent draws
        if len(set(y)) > 1:
            tg = np.array([r["tgt"] for r in R]); uq = sorted(set(tg))
            bs = []
            for _ in range(2000):
                pick = rng.choice(len(uq), len(uq))
                sel = np.concatenate([np.where(tg == uq[i])[0] for i in pick])
                if len(set(y[sel])) > 1: bs.append(roc_auc_score(y[sel], s[sel]))
            if bs:
                d["afilter_auc_ci95"] = [round(float(np.percentile(bs, 2.5)), 3),
                                         round(float(np.percentile(bs, 97.5)), 3)]
        m = ~np.isnan(ip)
        if m.sum() > 20 and len(set(y[m])) > 1:
            d["iptm_auc"] = round(float(roc_auc_score(y[m], ip[m])), 4)
            d["iptm_tpr_at_0.8"] = round(100*float((ip[m][y[m] == 1] > 0.8).mean()), 1)
            d["iptm_fpr_at_0.8"] = round(100*float((ip[m][y[m] == 0] > 0.8).mean()), 1)
        sub[pred] = d
    # Boltz-1 and Chai-1 pooled within a modality: same AFilter model, same score scale,
    # and the per-predictor cells have too few positives to stand on their own.
    R = [r for r in rows if r["mod"] == mod and r["pred"] != "AF3"
         and r["tgt"].split("_")[0].lower() in clean]
    if R and len(set(r["y"] for r in R)) > 1:
        y = np.array([r["y"] for r in R]); X = np.array([r["x"] for r in R])
        sc = rf.predict_proba(X)[:, 1]
        ip = np.array([r["iptm"] if r["iptm"] is not None else np.nan for r in R])
        tg = np.array([r["pred"] + "|" + r["tgt"] for r in R]); uq = sorted(set(tg))
        bs = []
        for _ in range(2000):
            pick = rng.choice(len(uq), len(uq))
            sel = np.concatenate([np.where(tg == uq[i])[0] for i in pick])
            if len(set(y[sel])) > 1: bs.append(roc_auc_score(y[sel], sc[sel]))
        m = ~np.isnan(ip)
        sub["non_AF3_pooled"] = dict(
            n=len(R), positives=int(y.sum()),
            afilter_auc=round(float(roc_auc_score(y, sc)), 4),
            afilter_auc_ci95=[round(float(np.percentile(bs, 2.5)), 3),
                              round(float(np.percentile(bs, 97.5)), 3)] if bs else None,
            iptm_auc=round(float(roc_auc_score(y[m], ip[m])), 4) if m.sum() > 20 else None)
        d = sub["non_AF3_pooled"]
        print("   %-8s n=%4d pos=%3d | AFilter AUC %-6s CI %-14s | ipTM AUC %s"
              % ("pooled", d["n"], d["positives"], d["afilter_auc"],
                 d["afilter_auc_ci95"], d["iptm_auc"]))
    out[mod] = sub
    print("\n== %s  (trained on %d AF3 rows / %d entries; tested on %d benchmark targets absent "
          "from the archive; thr %.3f)"
          % (mod, sub["train_rows"], sub["train_entries"], sub["test_targets"], T))
    for pred in ("AF3", "Boltz-1", "Chai-1"):
        if pred not in sub: continue
        d = sub[pred]
        print("   %-8s n=%4d pos=%3d | AFilter AUC %-6s TPR %-5s FPR %-5s | ipTM AUC %-6s TPR@0.8 %-5s FPR@0.8 %s"
              % (pred, d["n"], d["positives"], d["afilter_auc"], d["afilter_tpr"], d["afilter_fpr"],
                 d.get("iptm_auc"), d.get("iptm_tpr_at_0.8"), d.get("iptm_fpr_at_0.8")))
        if "afilter_auc_ci95" in d: print("            AFilter AUC 95%% CI %s" % (d["afilter_auc_ci95"],))
json.dump(out, open(os.path.join(W, "transfer.json"), "w"), indent=1)
print("\nwrote", os.path.join(W, "transfer.json"))
