"""DockQ every prediction against its crystal reference.

The label rule AFilter uses is DockQ > 0.49 and iRMSD < 2.0 for a correct pose, DockQ <= 0.40 and
iRMSD >= 2.0 for an incorrect one. Only antigen-containing interfaces count: for an antibody the
H-L interface is always near-native and would mask the epitope being wrong, which is the thing
being judged. Where both H-A and L-A exist they are combined, weighted by native contact count.
"""
import os, csv, sys, json
from multiprocessing import Pool
try:
    from DockQ.DockQ import load_PDB, run_on_all_native_interfaces
except ImportError:
    raise SystemExit("v56_transfer_dockq needs the DockQ package, which is not in environment.yml\n"
                     "because it is only used to recompute the raw per-pair scores:  pip install DockQ")

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
WORKDIR = os.environ.get("XFER_WORK", os.path.join(ROOT, "_xfer", "work"))

IDX = os.environ.get("IDX", os.path.join(WORKDIR, "/index.csv".lstrip("/")))
OUT = os.environ.get("OUT", os.path.join(WORKDIR, "/dockq.csv".lstrip("/")))
AG  = "A"

def one(row):
    pred, mod, tgt, model, pm, px = row
    try:
        m = load_PDB(pm); n = load_PDB(px)
        chains = [c.id for c in n]
        cmap = {c: c for c in chains}
        res, _ = run_on_all_native_interfaces(m, n, chain_map=cmap)
        tot = w = irms = 0.0
        for k, v in res.items():
            if AG not in (v.get("chain1"), v.get("chain2")): continue
            nt = float(v.get("nat_total") or 1)
            tot += float(v["DockQ"]) * nt; w += nt
            irms = max(irms, float(v["iRMSD"]))
        if w == 0: return None
        return (pred, mod, tgt, model, round(tot / w, 4), round(irms, 4), pm)
    except Exception as e:
        return ("ERR", mod, tgt, model, repr(e)[:120], "", pm)

if __name__ == "__main__":
    rows = list(csv.reader(open(IDX)))[1:]
    with Pool(8) as p:
        res = [r for r in p.imap_unordered(one, rows, chunksize=4) if r]
    ok = [r for r in res if r[0] != "ERR"]; bad = [r for r in res if r[0] == "ERR"]
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["predictor","modality","target","model","dockq","irmsd","pred"])
        w.writerows(ok)
    print("scored %d, failed %d" % (len(ok), len(bad)))
    for b in bad[:5]: print("  ERR", b[2], b[3], b[4])
