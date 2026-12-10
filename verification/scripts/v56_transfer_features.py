"""The 36 AFilter interface-energy features for the transfer set.

Identical to the archive's S5 step - pdb2sql contacts at 6 A, the explicit REF2015 weights,
per-residue unweighted term values summed over each side's contact residues - except that the
chain roles come from the benchmark's own naming (A is the antigen, everything else the antibody)
instead of being parsed out of the AFilter file names.
"""
import sys, os, csv, json, time
IDX  = os.environ.get("DQ",  os.path.join(WORKDIR, "/dockq.csv".lstrip("/")))
OUT  = os.environ.get("OUT", os.path.join(WORKDIR, "/feat".lstrip("/")))
SH, NS = int(sys.argv[1]), int(sys.argv[2])

import pyrosetta
from pyrosetta.rosetta.core.scoring import ScoreFunction
import pyrosetta.rosetta.core.scoring as S
from pdb2sql import interface

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
WORKDIR = os.environ.get("XFER_WORK", os.path.join(ROOT, "_xfer", "work"))
pyrosetta.init("-mute all", silent=True)

WEIGHTS = [("fa_elec",1.0),("fa_dun",0.7),("hbond_sr_bb",1.0),("hbond_lr_bb",1.0),
           ("hbond_bb_sc",1.0),("hbond_sc",1.0),("fa_atr",1.0),("fa_rep",0.55),
           ("fa_sol",1.0),("rama_prepro",0.45),("p_aa_pp",0.6),("fa_intra_sol",1.0),
           ("yhh_planarity",0.625),("fa_intra_rep",0.005),("lk_ball_wtd",1.0),
           ("pro_close",1.25),("dslf_fa13",1.25),("omega",0.4)]
TERMS = [t for t, _ in WEIGHTS]
sfxn = ScoreFunction()
for n, w in WEIGHTS: sfxn.set_weight(getattr(S, n), w)
TERM = {t: getattr(S, t) for t in TERMS}

rows = [r for i, r in enumerate(csv.DictReader(open(IDX))) if i % NS == SH]
out, errs = {}, []
t0 = time.time()
for r in rows:
    p = r["pred"]
    key = "%s|%s|%s|%s" % (r["predictor"], r["modality"], r["target"], r["model"])
    try:
        chains = []
        for ln in open(p):
            if ln.startswith("ATOM") and ln[21] not in chains: chains.append(ln[21])
        ag = [c for c in chains if c == "A"]
        ab = [c for c in chains if c != "A"]
        if not ag or not ab: raise ValueError("chains %r" % chains)
        itf = interface(p)
        res = {"Ab": [], "Ag": []}; seen = {"Ab": set(), "Ag": set()}
        for a in ab:
            for g in ag:
                c = itf.get_contact_residues(cutoff=6, chain1=a, chain2=g)
                for side, ch in (("Ab", a), ("Ag", g)):
                    for q in c.get(ch, []):
                        k = (q[0], q[1])
                        if k not in seen[side]: seen[side].add(k); res[side].append(k)
        pose = pyrosetta.pose_from_pdb(p); sfxn(pose)
        info = pose.pdb_info(); en = pose.energies()
        rec = {}
        for side in ("Ab", "Ag"):
            ids = [info.pdb2pose(chain=str(c), res=int(x)) for c, x in res[side]]
            ids = [i for i in ids if i > 0]
            for t in TERMS:
                rec["%s_%s" % (side, t)] = sum(en.residue_total_energies(i)[TERM[t]] for i in ids)
            rec["%s_n" % side] = len(ids)
        out[key] = rec
    except Exception as e:
        errs.append((key, repr(e)[:160]))
os.makedirs(OUT, exist_ok=True)
json.dump(dict(data=out, errors=errs, seconds=time.time()-t0),
          open(os.path.join(OUT, "shard_%d.json" % SH), "w"))
print("shard %d: %d ok, %d errors, %.0fs" % (SH, len(out), len(errs), time.time()-t0))
