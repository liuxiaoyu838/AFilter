"""Index the benchmark: every prediction paired with its crystal reference."""
import os, re, csv, sys, collections

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
WORKDIR = os.environ.get("XFER_WORK", os.path.join(ROOT, "_xfer", "work"))
B = os.environ["BENCH"]
OUT = os.environ.get("OUT", os.path.join(WORKDIR, "/index.csv".lstrip("/")))
MOD = {"nanobody": "vhh", "antibody": "vhvl"}

def xtal_index(t):
    d = os.path.join(B, "Xtal", t, "bound")
    out = {}
    for f in os.listdir(d):
        if not f.endswith(".pdb"): continue
        k = re.sub(r"^(renum_fv_|renum_|fv_)", "", f)[:-4]
        out[k] = os.path.join(d, f)
    return out

rows = []
for t in ("nanobody", "antibody"):
    X = xtal_index(t)
    # AF3: fold_<target>_seed<N>_model_<M>.pdb  (names vary, so parse by target match)
    for pred, sub in (("AF3", os.path.join(B, "AF3", t, "bound")),
                      ("Boltz-1", os.path.join(B, "Boltz-1", t, "bound")),
                      ("Chai-1", os.path.join(B, "Chai-1", t, "bound"))):
        if pred == "Chai-1":
            for tgt in sorted(os.listdir(sub)):
                dd = os.path.join(sub, tgt)
                if not os.path.isdir(dd) or tgt not in X: continue
                for f in sorted(os.listdir(dd)):
                    if f.endswith(".pdb"):
                        rows.append((pred, MOD[t], tgt, f[:-4], os.path.join(dd, f), X[tgt]))
        else:
            for f in sorted(os.listdir(sub)):
                if not f.endswith(".pdb"): continue
                hit = [k for k in X if k in f]
                if not hit: continue
                tgt = max(hit, key=len)
                rows.append((pred, MOD[t], tgt, f[:-4], os.path.join(sub, f), X[tgt]))

with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["predictor", "modality", "target", "model", "pred", "xtal"])
    w.writerows(rows)
c = collections.Counter((r[0], r[1]) for r in rows)
for k in sorted(c): print("%-9s %-5s %5d predictions" % (k[0], k[1], c[k]))
print("total", len(rows), "| targets", len(set((r[1], r[2]) for r in rows)))
