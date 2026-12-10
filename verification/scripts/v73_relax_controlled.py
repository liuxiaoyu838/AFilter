"""v73: which repair destroys the signal -- repacking the side chains, or moving the backbone?

v72 repacked every side chain with the backbone held fixed and found the wrong-epitope excess
largely survives. v36 ran a full FastRelax and found the signal mostly gone. But those are
different structure sets and different scores, so they cannot be compared directly.

This runs all three on the SAME structures: as predicted, after repack-only (fixed backbone),
and after full FastRelax (backbone free). Stratified subset, 20 per group per modality plus
every available experimental structure, so the three columns are paired per structure.

    <py39>/bin/python -I v73_relax_controlled.py <shard> <nshard>
"""
import os, sys, glob, json, random

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
Z2 = os.path.join(ROOT, "_raw", "zip2", "AFilter_final_code&data_2", "AFilter")
RES = os.path.join(ROOT, "_verify", "results")
WORK = os.path.join(ROOT, "_verify", "work", "v73"); os.makedirs(WORK, exist_ok=True)
NAB = {"vhh": 1, "vhvl": 2}
SHARD, NSHARD = int(sys.argv[1]), int(sys.argv[2])
PER_GROUP = 20

import pyrosetta
from pyrosetta.rosetta.core.scoring import ScoreFunction
import pyrosetta.rosetta.core.scoring as S
from pyrosetta.rosetta.core.pack.task import TaskFactory, operation
from pyrosetta.rosetta.protocols.minimization_packing import PackRotamersMover
from pyrosetta.rosetta.protocols.relax import FastRelax
from pdb2sql import interface
pyrosetta.init("-mute all -ex1 -ex2", silent=True)

WEIGHTS = [("fa_elec",1.0),("fa_dun",0.7),("hbond_sr_bb",1.0),("hbond_lr_bb",1.0),
           ("hbond_bb_sc",1.0),("hbond_sc",1.0),("fa_atr",1.0),("fa_rep",0.55),
           ("fa_sol",1.0),("rama_prepro",0.45),("p_aa_pp",0.6),("fa_intra_sol",1.0),
           ("yhh_planarity",0.625),("fa_intra_rep",0.005),("lk_ball_wtd",1.0),
           ("pro_close",1.25),("dslf_fa13",1.25),("omega",0.4)]
sfxn = ScoreFunction()
for n, w in WEIGHTS:
    sfxn.set_weight(getattr(S, n), w)
FA_REP, FA_ATR = getattr(S, "fa_rep"), getattr(S, "fa_atr")


def strip_h(src, dst):
    with open(dst, "w") as o:
        for l in open(src):
            if not l.startswith(("ATOM  ", "HETATM")) or l[16] not in (" ", "A"):
                continue
            nm = l[12:16].strip()
            el = (l[76:78].strip() or nm[:1])
            if el == "H" or nm.startswith("H") or nm[:1].isdigit():
                continue
            o.write(l)
        o.write("END\n")


def contacts(path, ab, ag):
    itf = interface(path)
    out = {"Ab": [], "Ag": []}
    seen = {"Ab": set(), "Ag": set()}
    for a in ab:
        for g in ag:
            c = itf.get_contact_residues(cutoff=6, chain1=a, chain2=g)
            for side, ch in (("Ab", a), ("Ag", g)):
                for q in c.get(ch, []):
                    k = (q[0], int(q[1]))
                    if k not in seen[side]:
                        seen[side].add(k); out[side].append(k)
    return out


def aggregate(pose, want):
    info = pose.pdb_info(); en = pose.energies()
    rec = {}
    for side in ("Ab", "Ag"):
        ids = [info.pdb2pose(chain=str(c), res=int(r)) for c, r in want[side]]
        ids = [i for i in ids if i > 0]
        for nm, t in (("fa_rep", FA_REP), ("fa_atr", FA_ATR)):
            v = [en.residue_total_energies(i)[t] for i in ids]
            rec[f"{side}_{nm}"] = round(sum(v) / len(v), 5) if v else 0.0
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


def label(d, ir):
    if d > 0.49 and ir < 2.0: return "correct"
    if d <= 0.40 and ir >= 2.0: return "wrong"
    return None


# stratified, deterministic
pool = {}
for mod in ("vhh", "vhvl"):
    base = os.path.join(Z2, f"{mod}_AF3_ML")
    buckets = {"native": [], "correct": [], "wrong": []}
    for tid in sorted(os.listdir(base)):
        tdir = os.path.join(base, tid)
        nat = os.path.join(tdir, tid + ".pdb")
        if not (os.path.isdir(tdir) and os.path.exists(nat)):
            continue
        buckets["native"].append((mod, tid, "native", nat))
        dq = dockq(os.path.join(tdir, "DockQ_log.csv"))
        for p in sorted(glob.glob(os.path.join(tdir, "AF3_pdb_output_log", "*.pdb"))):
            b = os.path.basename(p)
            stem = b[:-10] if b.endswith("_model.pdb") else b[:-4]
            if stem in dq:
                g = label(*dq[stem])
                if g:
                    buckets[g].append((mod, tid, stem, p))
    for g in ("correct", "wrong"):
        rnd = random.Random(0)
        rnd.shuffle(buckets[g])
        buckets[g] = sorted(buckets[g][:PER_GROUP])
    pool[mod] = buckets

jobs = [j for mod in ("vhh", "vhvl") for g in ("native", "correct", "wrong")
        for j in pool[mod][g]]
jobs = [j for i, j in enumerate(jobs) if i % NSHARD == SHARD]

out, errs = [], []
for mod, tid, stem, path in jobs:
    try:
        tmp = os.path.join(WORK, f"{SHARD}.pdb")
        strip_h(path, tmp)
        ch = []
        for l in open(tmp):
            if l.startswith("ATOM  ") and l[21] not in ch:
                ch.append(l[21])
        ab, ag = ch[:NAB[mod]], ch[NAB[mod]:]
        if not ab or not ag:
            errs.append((mod, tid, stem, "chains")); continue
        want = contacts(tmp, ab, ag)
        rec = dict(modality=mod, target=tid, structure=stem)
        dq = dockq(os.path.join(Z2, f"{mod}_AF3_ML", tid, "DockQ_log.csv"))
        rec["group"] = "native" if stem == "native" else label(*dq[stem])

        pose = pyrosetta.pose_from_pdb(tmp); sfxn(pose)
        rec["as_predicted"] = aggregate(pose, want)

        p2 = pose.clone()
        tf = TaskFactory()
        tf.push_back(operation.InitializeFromCommandline())
        tf.push_back(operation.RestrictToRepacking())
        PackRotamersMover(sfxn, tf.create_task_and_apply_taskoperations(p2)).apply(p2)
        sfxn(p2)
        rec["repack_fixed_backbone"] = aggregate(p2, want)

        p3 = pose.clone()
        fr = FastRelax(sfxn, 1)          # standard protocol, backbone free
        fr.apply(p3)
        sfxn(p3)
        rec["full_fastrelax"] = aggregate(p3, want)

        out.append(rec)
        os.remove(tmp)
        print(f"  {mod} {tid} {stem[:28]:28s} {rec['group']:8s} "
              f"{rec['as_predicted']['Ab_fa_rep']:7.2f} -> "
              f"{rec['repack_fixed_backbone']['Ab_fa_rep']:7.2f} -> "
              f"{rec['full_fastrelax']['Ab_fa_rep']:7.2f}", flush=True)
    except Exception as e:
        errs.append((mod, tid, stem, repr(e)[:160]))

json.dump(dict(rows=out, errors=errs), open(os.path.join(RES, f"v73_shard{SHARD}.json"), "w"))
print(f"shard {SHARD}: {len(out)} done, {len(errs)} errors")
