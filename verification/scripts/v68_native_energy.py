"""v68: score the experimental structures with the SAME protocol as the predictions.

If a correct-epitope AF3 model were packed like a crystal structure, its interface fa_rep
would match the crystal's. Anything above that gap is residual AF3 packing error, which is
what a relax run removes. So this script puts natives and predictions through one pipeline:

  strip hydrogens -> PyRosetta pose_from_pdb (rebuilds H, no relax, no repack)
  -> explicit REF2015 weights (the archive's own list) -> per-residue unweighted terms
  -> aggregate over the 6 A inter-chain contact residues (pdb2sql), per side

and additionally measures the geometry the energy is reacting to:

  worst_overlap_A    max over interface heavy-atom pairs of (r_i + r_j - d)
  n_overlap_0.4      how many such pairs overlap by more than 0.4 A
  n_overlap_0.8      ... by more than 0.8 A

    <py39>/bin/python -I v68_native_energy.py <shard> <nshard>
"""
import os, sys, glob, json, math, collections

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
Z2 = os.path.join(ROOT, "_raw", "zip2", "AFilter_final_code&data_2", "AFilter")
RES = os.path.join(ROOT, "_verify", "results"); os.makedirs(RES, exist_ok=True)
WORK = os.path.join(ROOT, "_verify", "work", "v68"); os.makedirs(WORK, exist_ok=True)
NAB = {"vhh": 1, "vhvl": 2}
SHARD, NSHARD = int(sys.argv[1]), int(sys.argv[2])

TERMS = ["fa_elec", "fa_dun", "hbond_sr_bb", "hbond_lr_bb", "hbond_bb_sc", "hbond_sc",
         "fa_atr", "fa_rep", "fa_sol", "rama_prepro", "p_aa_pp", "fa_intra_sol",
         "yhh_planarity", "fa_intra_rep", "lk_ball_wtd", "pro_close", "dslf_fa13", "omega"]
WEIGHTS = [("fa_elec", 1.0), ("fa_dun", 0.7), ("hbond_sr_bb", 1.0), ("hbond_lr_bb", 1.0),
           ("hbond_bb_sc", 1.0), ("hbond_sc", 1.0), ("fa_atr", 1.0), ("fa_rep", 0.55),
           ("fa_sol", 1.0), ("rama_prepro", 0.45), ("p_aa_pp", 0.6), ("fa_intra_sol", 1.0),
           ("yhh_planarity", 0.625), ("fa_intra_rep", 0.005), ("lk_ball_wtd", 1.0),
           ("pro_close", 1.25), ("dslf_fa13", 1.25), ("omega", 0.4)]
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}

import pyrosetta
from pyrosetta.rosetta.core.scoring import ScoreFunction
import pyrosetta.rosetta.core.scoring as S
from pdb2sql import interface
pyrosetta.init("-mute all", silent=True)
sfxn = ScoreFunction()
for n, w in WEIGHTS:
    sfxn.set_weight(getattr(S, n), w)
TERM = {t: getattr(S, t) for t in TERMS}


def strip_h(src, dst):
    with open(dst, "w") as o:
        for l in open(src):
            if not l.startswith(("ATOM  ", "HETATM")):
                continue
            if l[16] not in (" ", "A"):
                continue
            nm = l[12:16].strip()
            el = (l[76:78].strip() or nm[:1])
            if el == "H" or nm.startswith("H") or nm[:1].isdigit():
                continue
            o.write(l)
        o.write("END\n")


def heavy(path):
    out = collections.defaultdict(list)
    for l in open(path):
        if not l.startswith("ATOM  "):
            continue
        nm = l[12:16].strip()
        el = (l[76:78].strip() or nm[:1])
        out[l[21]].append((float(l[30:38]), float(l[38:46]), float(l[46:54]),
                           VDW.get(el, 1.70)))
    return out


def clashes(path, ab, ag):
    at = heavy(path)
    A = [p for c in ab for p in at.get(c, [])]
    G = [p for c in ag for p in at.get(c, [])]
    worst, n4, n8 = 0.0, 0, 0
    for a in A:
        for g in G:
            dx, dy, dz = a[0] - g[0], a[1] - g[1], a[2] - g[2]
            if abs(dx) > 4.0 or abs(dy) > 4.0 or abs(dz) > 4.0:
                continue
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            ov = a[3] + g[3] - d
            if ov > worst:
                worst = ov
            if ov > 0.4:
                n4 += 1
            if ov > 0.8:
                n8 += 1
    return round(worst, 3), n4, n8


def score(path, ab, ag):
    itf = interface(path)
    res = {"Ab": [], "Ag": []}
    seen = {"Ab": set(), "Ag": set()}
    for a in ab:
        for g in ag:
            c = itf.get_contact_residues(cutoff=6, chain1=a, chain2=g)
            for side, ch in (("Ab", a), ("Ag", g)):
                for q in c.get(ch, []):
                    k = (q[0], q[1])
                    if k not in seen[side]:
                        seen[side].add(k); res[side].append(k)
    pose = pyrosetta.pose_from_pdb(path)
    sfxn(pose)
    info = pose.pdb_info(); en = pose.energies()
    rec = {}
    for side in ("Ab", "Ag"):
        ids = [info.pdb2pose(chain=str(c), res=int(r)) for c, r in res[side]]
        ids = [i for i in ids if i > 0]
        for t in TERMS:
            vals = [en.residue_total_energies(i)[TERM[t]] for i in ids]
            rec[f"{side}_{t}"] = round(sum(vals) / len(vals), 5) if vals else 0.0
        rec[f"{side}_n"] = len(ids)
    return rec


def dockq(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        f = line.strip().split(",")
        if len(f) >= 5 and f[1] == "DockQ":
            out[f[0]] = (float(f[2]), float(f[4]))
    return out


jobs = []
for mod in ("vhh", "vhvl"):
    base = os.path.join(Z2, f"{mod}_AF3_ML")
    for tid in sorted(os.listdir(base)):
        tdir = os.path.join(base, tid)
        nat = os.path.join(tdir, tid + ".pdb")
        if not (os.path.isdir(tdir) and os.path.exists(nat)):
            continue
        dq = dockq(os.path.join(tdir, "DockQ_log.csv"))
        jobs.append((mod, tid, "native", nat, None, None))
        for p in sorted(glob.glob(os.path.join(tdir, "AF3_pdb_output_log", "*.pdb"))):
            b = os.path.basename(p)
            stem = b[:-10] if b.endswith("_model.pdb") else b[:-4]
            if stem in dq:
                jobs.append((mod, tid, stem, p, dq[stem][0], dq[stem][1]))
jobs = [j for i, j in enumerate(jobs) if i % NSHARD == SHARD]

out, errs = [], []
for mod, tid, stem, path, dq, irms in jobs:
    try:
        tmp = os.path.join(WORK, f"{mod}_{tid}_{stem}_{SHARD}.pdb")
        strip_h(path, tmp)
        ch = []
        for l in open(tmp):
            if l.startswith("ATOM  ") and l[21] not in ch:
                ch.append(l[21])
        ab, ag = ch[:NAB[mod]], ch[NAB[mod]:]
        if not ab or not ag:
            errs.append((mod, tid, stem, "chain split")); continue
        rec = score(tmp, ab, ag)
        w, n4, n8 = clashes(tmp, ab, ag)
        rec.update(modality=mod, target=tid, structure=stem,
                   kind="native" if stem == "native" else "prediction",
                   dockq=dq, irmsd=irms, worst_overlap_A=w,
                   n_overlap_0p4=n4, n_overlap_0p8=n8)
        out.append(rec)
        os.remove(tmp)
    except Exception as e:
        errs.append((mod, tid, stem, repr(e)[:160]))

json.dump(dict(rows=out, errors=errs), open(os.path.join(RES, f"v68_shard{SHARD}.json"), "w"))
print(f"shard {SHARD}: {len(out)} scored, {len(errs)} errors")
