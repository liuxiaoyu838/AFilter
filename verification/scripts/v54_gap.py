"""Where does the published AFilter-over-ipTM margin actually come from?

The paper reports 97.84 % vs 82.73 % (VHH) and 92.52 % vs 79.44 % (VHVL). Three things differ
between the two sides of that comparison. This varies them one at a time, on the same rows:

  E  the evaluation set   - with experimental structures as positives, or AF3 predictions only
  T  ipTM's threshold     - the paper's fixed 0.8, or the same TPR >= 0.90 rule AFilter is given
  L  AFilter's training   - the deployed model (which saw these rows), or retrained with the
                            test PDB entries held out

Every cell is scored on the same PDB-grouped test splits, so the four corners are comparable.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import roc_curve, roc_auc_score
from paths import MATRIX, save

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
CONF = os.environ.get("CONFDIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "af3_confidence"))
OUTER = 40
PAPER = {"vhh": dict(afilter=97.84, iptm=82.73), "vhvl": dict(afilter=92.52, iptm=79.44)}

def acc_at_tpr90(yv, s):
    fpr, tpr, thr = roc_curve(yv, s)
    ok = [i for i in range(len(tpr)) if tpr[i] >= 0.90]
    i = min(ok, key=lambda i: fpr[i]) if ok else int(np.argmax(tpr))
    return 100.0 * float(((s > thr[i]).astype(int) == yv).mean())

def acc_fixed(yv, s, t):
    return 100.0 * float(((s > t).astype(int) == yv).mean())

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
            if r["afilter_proba"] and r["pdb_id"] in pos]
    idx = np.array([pos[r["pdb_id"]] for r in rows])
    y   = ya[idx]
    g   = np.array([r["pdb"] for r in rows])
    ip  = np.array([float(r["iptm_abag_max"]) for r in rows])
    dep = np.array([float(r["afilter_proba"]) for r in rows])
    exp = np.array([r["source"] == "experimental" for r in rows])

    # ---- mechanism: how does the 0.8 cutoff treat experimental positives? ----------
    mech = dict(
        tpr_on_experimental_positives=round(100*float((ip[exp & (y == 1)] > 0.8).mean()), 1),
        tpr_on_af3_positives=round(100*float((ip[~exp & (y == 1)] > 0.8).mean()), 1),
        n_experimental_positives=int((exp & (y == 1)).sum()),
        n_af3_positives=int((~exp & (y == 1)).sum()))

    cells = {k: [] for k in ("E_all_T_fixed_L_dep", "E_all_T_tuned_L_dep",
                             "E_all_T_tuned_L_retrain", "E_af3_T_fixed_L_dep",
                             "E_af3_T_tuned_L_dep", "E_af3_T_tuned_L_retrain",
                             "iptm_all_fixed", "iptm_all_tuned",
                             "iptm_af3_fixed", "iptm_af3_tuned")}
    for o in range(OUTER):
        _, te = next(GroupShuffleSplit(n_splits=1, test_size=.3, random_state=o)
                     .split(np.zeros((len(y), 1)), y, groups=g))
        held = set(g[te])
        trn = np.where(~np.isin(ga, list(held)))[0]
        if len(set(ya[trn])) < 2: continue
        rf = RandomForestClassifier(n_estimators=100, max_depth=5, random_state=o).fit(Xa[trn], ya[trn])
        for tag, sel in (("all", np.ones(len(te), bool)), ("af3", ~exp[te])):
            t = te[sel]
            if len(set(y[t])) < 2: continue
            ret = rf.predict_proba(Xa[idx[t]])[:, 1]
            cells[f"E_{tag}_T_fixed_L_dep"].append(acc_at_tpr90(y[t], dep[t]))
            cells[f"E_{tag}_T_tuned_L_dep"].append(acc_at_tpr90(y[t], dep[t]))
            cells[f"E_{tag}_T_tuned_L_retrain"].append(acc_at_tpr90(y[t], ret))
            cells[f"iptm_{tag}_fixed"].append(acc_fixed(y[t], ip[t], 0.8))
            cells[f"iptm_{tag}_tuned"].append(acc_at_tpr90(y[t], ip[t]))
    med = {k: round(float(np.median(v)), 2) for k, v in cells.items() if v}

    # ---- the three one-at-a-time steps, from the published corner -----------------
    base_af, base_ip = med["E_all_T_fixed_L_dep"], med["iptm_all_fixed"]
    steps = [
        ("published corner (E=all, T=0.8, L=deployed)", base_af, base_ip),
        ("T only: give ipTM the same TPR>=0.90 rule",   base_af, med["iptm_all_tuned"]),
        ("E only: AF3 predictions only, T back to 0.8", med["E_af3_T_fixed_L_dep"], med["iptm_af3_fixed"]),
        ("L only: retrain AFilter, entries held out",   med["E_all_T_tuned_L_retrain"], base_ip),
        ("all three together",                          med["E_af3_T_tuned_L_retrain"], med["iptm_af3_tuned"]),
    ]
    out[m] = dict(paper=PAPER[m], cells=med, mechanism=mech,
                  steps=[dict(step=s, afilter=a, iptm=i, gap=round(a - i, 2)) for s, a, i in steps])
    print("== %s   paper: AFilter %.2f vs ipTM %.2f, gap %+.2f"
          % (m, PAPER[m]["afilter"], PAPER[m]["iptm"], PAPER[m]["afilter"] - PAPER[m]["iptm"]))
    print("   ipTM@0.8 recovers %.1f%% of experimental positives (n=%d) but %.1f%% of AF3 positives (n=%d)"
          % (mech["tpr_on_experimental_positives"], mech["n_experimental_positives"],
             mech["tpr_on_af3_positives"], mech["n_af3_positives"]))
    for s, a, i in steps:
        print("   %-46s AFilter %6.2f   ipTM %6.2f   gap %+6.2f" % (s, a, i, a - i))

save("v54_gap.json", out)
