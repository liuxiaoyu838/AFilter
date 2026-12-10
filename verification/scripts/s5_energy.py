"""S5: recompute the per-residue REF2015 interface energies, exactly as the archived scripts do.

Interface residues: any inter-chain heavy-atom pair within 6 A (pdb2sql).
Score function: the explicit REF2015 weights the archived script sets, not get_fa_scorefxn().
Per-residue values: pose.energies().residue_total_energies(i)[term] - unweighted.
Aggregates: mean and sum over the contact residues of each side.

    python -I s5_energy.py <vhh|vhvl> <shard_index> <shard_count>
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, time
from paths import WORK, RES, TERMS
from chain_roles import assign

MOD, SHARD, NSHARD = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
SDIR = os.path.join(WORK, "struct", MOD)

import pyrosetta
from pyrosetta.rosetta.core.scoring import ScoreFunction
import pyrosetta.rosetta.core.scoring as S
from pdb2sql import interface

pyrosetta.init("-mute all", silent=True)

WEIGHTS = [("fa_elec",1.0),("fa_dun",0.7),("hbond_sr_bb",1.0),("hbond_lr_bb",1.0),
           ("hbond_bb_sc",1.0),("hbond_sc",1.0),("fa_atr",1.0),("fa_rep",0.55),
           ("fa_sol",1.0),("rama_prepro",0.45),("p_aa_pp",0.6),("fa_intra_sol",1.0),
           ("yhh_planarity",0.625),("fa_intra_rep",0.005),("lk_ball_wtd",1.0),
           ("pro_close",1.25),("dslf_fa13",1.25),("omega",0.4)]
sfxn = ScoreFunction()
for name, w in WEIGHTS:
    sfxn.set_weight(getattr(S, name), w)
TERM = {t: getattr(S, t) for t, _ in WEIGHTS}

files = sorted(f for f in os.listdir(SDIR) if f.endswith(".pdb"))
files = [f for i, f in enumerate(files) if i % NSHARD == SHARD]

out = {}
t0 = time.time(); n_ok = 0; errs = []
for f in files:
    p = os.path.join(SDIR, f)
    try:
        ab, ag, _ = assign(p)
        itf = interface(p)
        res = {"Ab": [], "Ag": []}
        seen = {"Ab": set(), "Ag": set()}
        for a in ab:
            for g in ag:
                c = itf.get_contact_residues(cutoff=6, chain1=a, chain2=g)
                for side, ch in (("Ab", a), ("Ag", g)):
                    for q in c.get(ch, []):
                        key = (q[0], q[1])
                        if key not in seen[side]:
                            seen[side].add(key); res[side].append(key)
        pose = pyrosetta.pose_from_pdb(p)
        sfxn(pose)
        info = pose.pdb_info(); en = pose.energies()
        rec = {}
        for side in ("Ab", "Ag"):
            ids = [info.pdb2pose(chain=str(c), res=int(r)) for c, r in res[side]]
            ids = [i for i in ids if i > 0]
            for t in TERMS:
                vals = [en.residue_total_energies(i)[TERM[t]] for i in ids]
                rec[f"{side}_{t}"] = dict(avg=(sum(vals)/len(vals) if vals else 0.0),
                                          total=sum(vals), n=len(vals))
        out[f[:-4]] = rec
        n_ok += 1
    except Exception as e:
        errs.append((f, repr(e)[:200]))
dt = time.time() - t0
res_path = os.path.join(RES, f"s5_{MOD}_{SHARD}.json")
json.dump(dict(done=n_ok, errors=errs, seconds=dt, per_structure=dt/max(1,n_ok), data=out),
          open(res_path, "w"))
print(f"{MOD} shard {SHARD}: {n_ok} structures in {dt:.0f}s "
      f"({dt/max(1,n_ok):.2f}s each), {len(errs)} errors -> {res_path}")
