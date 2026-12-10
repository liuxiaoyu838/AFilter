#!/usr/bin/env python3
"""Self-check for the AFilter deposit.

    python tools/verify_release.py            checksums, then the headline numbers
    python tools/verify_release.py --quick    skip the checksum pass

Needs only the standard library plus the tables in data/. Nothing licensed, no structures.
"""
import os, sys, csv, hashlib, re, collections

ROOT = os.environ.get("AFILTER_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
QUICK = "--quick" in sys.argv
fails = []

def check(label, got, want, tol=None):
    ok = (abs(got-want) <= tol) if (tol is not None and isinstance(got,(int,float))) else (got == want)
    print(("  pass  " if ok else "  FAIL  ") + label + "  [got %s]" % (got,))
    if not ok: fails.append(label)

def rows(rel, **kw):
    with open(os.path.join(ROOT, rel), newline="", **kw) as fh:
        return [r for r in csv.DictReader(fh)]

def raw(rel):
    with open(os.path.join(ROOT, rel), newline="") as fh:
        return [r for r in csv.reader(fh) if r and any(x.strip() for x in r)]

print("AFilter deposit self-check")
print("root:", ROOT)

# ---------------------------------------------------------------- checksums
if not QUICK:
    print("\nCHECKSUMS")
    man = os.path.join(ROOT, "MANIFEST.csv")
    if not os.path.exists(man):
        print("  FAIL  MANIFEST.csv is missing"); fails.append("manifest")
    else:
        bad = miss = n = 0
        with open(man, newline="") as fh:
            for r in csv.DictReader(fh):
                p = os.path.join(ROOT, r["path"]); n += 1
                if not os.path.exists(p): miss += 1; continue
                h = hashlib.sha256()
                with open(p, "rb") as f:
                    for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
                if h.hexdigest() != r["sha256"]: bad += 1
        check("%d files listed, all present" % n, miss, 0)
        check("%d files listed, all match their checksum" % n, bad, 0)

# ---------------------------------------------------------------- matrices
print("\nMODELLING MATRICES")
for m, nrow, af3, sab, rcsb, pos, neg in (("vhh", 1465, 1126, 270, 69, 769, 696),
                                          ("vhvl", 2620, 1728, 776, 116, 1577, 1043)):
    rs = rows("data/modelling_matrices/no_relax_%s_interface_energies_5.csv" % m)
    check("%s: %d rows" % (m, nrow), len(rs), nrow)
    src = collections.Counter("AlphaFold3" if "_AlphaFold3_" in r["pdb_id"]
                              else "SAbDab" if "_SAbDab_" in r["pdb_id"]
                              else "rcsb" for r in rs)
    check("%s: %d AF3 + %d SAbDab + %d external" % (m, af3, sab, rcsb),
          (src["AlphaFold3"], src["SAbDab"], src["rcsb"]), (af3, sab, rcsb))
    check("%s: %d positive / %d negative" % (m, pos, neg),
          (sum(1 for r in rs if r["output"] == "1"), sum(1 for r in rs if r["output"] == "0")),
          (pos, neg))
    bad = 0
    for r in rs:
        dq, ir = r["DockQ_score"].strip(), r["iRMSD_score"].strip()
        if dq in ("", "-") or ir in ("", "-"): continue
        dq, ir = float(dq), float(ir)
        exp = 1 if (dq > 0.49 and ir < 2.0) else 0 if (dq <= 0.40 and ir >= 2.0) else None
        if exp is not None and exp != int(r["output"]): bad += 1
    check("%s: the label rule reproduces every label" % m, bad, 0)

# ---------------------------------------------------------------- splits
print("\nSPLITS")
for m, tr, va, bal in (("vhh", 1172, 278, 139), ("vhvl", 2120, 428, 214)):
    t = rows("data/splits/New_%s_train_set.csv" % m)
    v = rows("data/splits/New_%s_valid_set.csv" % m)
    check("%s: %d training rows" % (m, tr), len(t), tr)
    check("%s: %d validation rows" % (m, va), len(v), va)
    c = collections.Counter(r["output"] for r in v)
    check("%s: validation balanced at %d/%d" % (m, bal, bal), (c["0"], c["1"]), (bal, bal))

# ---------------------------------------------------------------- external test
print("\nEXTERNAL TEST SET (June-November 2025)")
NUM = re.compile(r"-?\d+\.?\d*")
for m, want, tot in (("vhh", 165, 180), ("vhvl", 157, 180)):
    base = os.path.join(ROOT, "data", "external_test", m)
    ok = n = 0
    for d in sorted(os.listdir(base)):
        p = os.path.join(base, d, "Final_Log.csv")
        if not os.path.exists(p): continue
        for r in csv.reader(open(p)):
            if not r or not r[0].strip(): continue
            n += 1
            if int(NUM.search(r[1]).group()) == int(NUM.search(r[2]).group()): ok += 1
    check("%s: %d/%d = %.1f%% accuracy" % (m, want, tot, 100.0*want/tot), (ok, n), (want, tot))

# ---------------------------------------------------------------- NeuroMab
print("\nNEUROMAB APPLICATION")
nm = raw("data/neuromab/neuromab_685_predictions.csv")
pr = [float(re.search(r"-?\d+\.\d+", r[-1]).group()) for r in nm]
check("685 prediction samples", len(pr), 685)
check("149 above the 0.611 threshold (21.8%)", sum(1 for p in pr if p > 0.611), 149)
clone = collections.defaultdict(list)
for r, p in zip(nm, pr):
    clone[re.match(r"fold_(.+?)_\d+_model_\d+$", r[0].strip()).group(1)].append(p)
check("46 clones", len(clone), 46)
check("19 clones retain no conformation",
      sum(1 for v in clone.values() if not any(p > 0.611 for p in v)), 19)

# ---------------------------------------------------------------- importance
print("\nFEATURE IMPORTANCE (500 runs)")
for m, third in (("vhh", "Ab_hbond_bb_sc"), ("vhvl", "Ag_omega")):
    with open(os.path.join(ROOT, "data/importance/%s_importance_500runs.csv" % m)) as fh:
        lines = [l.rstrip("\n").rstrip(",").split(",") for l in fh if l.strip()]
    hdr, data = lines[0], lines[1:]
    check("%s: 500 runs" % m, len(data), 500)
    mean = {h: sum(float(r[i]) for r in data)/len(data) for i, h in enumerate(hdr)}
    rank = [h.replace(m+"_", "") for h, _ in sorted(mean.items(), key=lambda kv: -kv[1])]
    check("%s: top two are Ab_fa_rep and Ag_fa_rep" % m, rank[:2], ["Ab_fa_rep", "Ag_fa_rep"])
    check("%s: third is %s, not rama_prepro" % (m, third), rank[2], third)

# ---------------------------------------------------------------- selected models
print("\nSELECTED MODELS")
for m, tn, tp, n, acc in (("vhh", 137, 135, 278, 97.84), ("vhvl", 198, 198, 428, 92.52)):
    p = os.path.join(ROOT, "data/model_eval_logs/s8_best_%s_RF_model_log.csv" % m)
    r = rows("data/model_eval_logs/s8_best_%s_RF_model_log.csv" % m) if os.path.exists(p) else None
    if not r: print("  skip  %s: selection log not present" % m); continue
    r = r[0]
    check("%s: confusion counts TN=%d TP=%d" % (m, tn, tp),
          (int(r["false_count"]), int(r["true_count"])), (tn, tp))
    a = 100.0*(int(r["false_count"])+int(r["true_count"]))/n
    check("%s: validation accuracy %.2f%%" % (m, acc), round(a, 2), acc)

# ---------------------------------------------------------------- ipTM baseline
print("\nipTM BASELINE (Figure 3E)")
for m, n, acc, tpr, fpr, cm in (("vhh",  278, 82.73, 69.78, 4.32, (97, 42, 6, 133)),
                                ("vhvl", 428, 79.44, 63.08, 4.21, (135, 79, 9, 205))):
    rel = "data/af3_confidence/iptm_%s.csv" % m
    if not os.path.exists(os.path.join(ROOT, rel)):
        print("  skip  %s: ipTM table not present" % m); continue
    r = rows(rel)
    check("%s: %d re-scored structures" % (m, n), len(r), n)
    check("%s: balanced 1:1" % m,
          sum(1 for x in r if x["label"] == "1"), n // 2)
    y = [int(x["label"]) for x in r]
    v = [float(x["iptm_abag_max"]) for x in r]
    tp = sum(1 for a_, b_ in zip(y, v) if a_ == 1 and b_ >= 0.8)
    fn = sum(1 for a_, b_ in zip(y, v) if a_ == 1 and b_ <  0.8)
    fp = sum(1 for a_, b_ in zip(y, v) if a_ == 0 and b_ >= 0.8)
    tn = sum(1 for a_, b_ in zip(y, v) if a_ == 0 and b_ <  0.8)
    check("%s: ipTM@0.8 confusion TP/FN/FP/TN" % m, (tp, fn, fp, tn), cm)
    check("%s: ipTM accuracy %.2f%%" % (m, acc), round(100.0*(tp+tn)/len(y), 2), acc)
    check("%s: ipTM TPR %.2f%%" % (m, tpr), round(100.0*tp/(tp+fn), 2), tpr)
    check("%s: ipTM FPR %.2f%%" % (m, fpr), round(100.0*fp/(fp+tn), 2), fpr)
    # the raw records back the table
    jl = "data/af3_confidence/%s_summary_confidences.jsonl" % m
    if os.path.exists(os.path.join(ROOT, jl)):
        import json as _json
        recs = [_json.loads(l) for l in open(os.path.join(ROOT, jl)) if l.strip()]
        check("%s: %d raw summary_confidences records" % (m, n), len(recs), n)
        byid = {x["pdb_id"]: x["summary_confidences"] for x in recs}
        check("%s: every table row has a raw record" % m,
              sum(1 for x in r if x["pdb_id"] in byid), n)
        def traces(x):
            cpi = byid[x["pdb_id"]]["chain_pair_iptm"]
            cells = [c for row in cpi for c in row]
            v = float(x["iptm_abag_max"])
            # the tabled value is one of the matrix's own cells, and it is an off-diagonal
            # one - a chain pair, never a chain's self-ipTM
            return (any(abs(v-c) < 1e-12 for c in cells)
                    and all(abs(v-cpi[i][i]) > 1e-12 for i in range(len(cpi))
                            if len(cpi) > 1))
        check("%s: tabled ipTM is an off-diagonal cell of the raw matrix" % m,
              sum(1 for x in r if traces(x)), n)

print("\n" + "="*66)
print("all checks passed" if not fails else "%d CHECKS FAILED:\n  - %s" % (len(fails), "\n  - ".join(fails)))
sys.exit(1 if fails else 0)
