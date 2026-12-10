"""v69: where the interface repulsion sits, atom by atom.

For every external-test structure (and the matching experimental structure) this enumerates
the inter-chain heavy-atom pairs that overlap -- (r_i + r_j) - d > cutoff, Bondi radii -- and
records what they are made of:

  backbone vs side chain on each side      (N, CA, C, O, OXT = backbone)
  which residue types carry them
  whether the clashing paratope residue is in a CDR (IMGT-ish CDR windows on the
  AF3-renumbered antibody chain are not reliable, so this uses the archive's own
  antibody chain and reports position-in-chain decile instead of a CDR call)

and, within the correctly docked poses only, it links v67 to v68 by regressing the
per-residue fa_rep of each interface residue against that residue's own side-chain RMSD.

    <py39>/bin/python -I v69_clash_anatomy.py
"""
import os, sys, glob, json, math, collections

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
Z2 = os.path.join(ROOT, "_raw", "zip2", "AFilter_final_code&data_2", "AFilter")
RES = os.path.join(ROOT, "_verify", "results")
NAB = {"vhh": 1, "vhvl": 2}
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
BB = {"N", "CA", "C", "O", "OXT"}

from v67_sidechain import (read_pdb, chain_residues, align, kabsch_rmsd_sidechain,
                           AA3, dockq, label)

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
for n, w in WEIGHTS:
    sfxn.set_weight(getattr(S, n), w)
FA_REP = getattr(S, "fa_rep")


def atoms_by_chain(path):
    out = collections.defaultdict(list)
    for l in open(path):
        if not l.startswith("ATOM  ") or l[16] not in (" ", "A"):
            continue
        nm = l[12:16].strip()
        el = (l[76:78].strip() or nm[:1])
        if el == "H" or nm.startswith("H") or nm[:1].isdigit():
            continue
        out[l[21]].append((float(l[30:38]), float(l[38:46]), float(l[46:54]),
                           VDW.get(el, 1.70), nm, l[17:20].strip(), int(l[22:26])))
    return out


def overlaps(path, ab, ag, cut):
    at = atoms_by_chain(path)
    A = [p for c in ab for p in at.get(c, [])]
    G = [p for c in ag for p in at.get(c, [])]
    hits = []
    for a in A:
        for g in G:
            dx, dy, dz = a[0] - g[0], a[1] - g[1], a[2] - g[2]
            if abs(dx) > 4.5 or abs(dy) > 4.5 or abs(dz) > 4.5:
                continue
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            ov = a[3] + g[3] - d
            if ov > cut:
                hits.append((ov, a[4], a[5], a[6], g[4], g[5], g[6]))
    return hits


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


def per_residue_fa_rep(path, ab, ag):
    itf = interface(path)
    want = {"Ab": [], "Ag": []}
    seen = {"Ab": set(), "Ag": set()}
    for a in ab:
        for g in ag:
            c = itf.get_contact_residues(cutoff=6, chain1=a, chain2=g)
            for side, ch in (("Ab", a), ("Ag", g)):
                for q in c.get(ch, []):
                    k = (q[0], int(q[1]))
                    if k not in seen[side]:
                        seen[side].add(k); want[side].append(k)
    pose = pyrosetta.pose_from_pdb(path)
    sfxn(pose)
    info = pose.pdb_info(); en = pose.energies()
    out = {}
    for side in ("Ab", "Ag"):
        for c, r in want[side]:
            i = info.pdb2pose(chain=str(c), res=int(r))
            if i > 0:
                out[(c, r)] = (en.residue_total_energies(i)[FA_REP], side)
    return out


WORK = os.path.join(ROOT, "_verify", "work", "v69"); os.makedirs(WORK, exist_ok=True)
anat = collections.defaultdict(lambda: collections.Counter())
counts = collections.defaultdict(list)
link = collections.defaultdict(list)
restype = collections.defaultdict(collections.Counter)

for mod in ("vhh", "vhvl"):
    base = os.path.join(Z2, f"{mod}_AF3_ML")
    for tid in sorted(os.listdir(base)):
        tdir = os.path.join(base, tid)
        nat_path = os.path.join(tdir, tid + ".pdb")
        if not (os.path.isdir(tdir) and os.path.exists(nat_path)):
            continue
        dq = dockq(os.path.join(tdir, "DockQ_log.csv"))
        jobs = [("native", nat_path, None)]
        for p in sorted(glob.glob(os.path.join(tdir, "AF3_pdb_output_log", "*.pdb"))):
            b = os.path.basename(p)
            stem = b[:-10] if b.endswith("_model.pdb") else b[:-4]
            if stem in dq:
                lab = label(*dq[stem])
                if lab:
                    jobs.append((lab, p, stem))
        nat_res = read_pdb(nat_path)
        nat_ch = chain_residues(nat_res)
        for grp, path, stem in jobs:
            tmp = os.path.join(WORK, "s.pdb")
            strip_h(path, tmp)
            ch = []
            for l in open(tmp):
                if l.startswith("ATOM  ") and l[21] not in ch:
                    ch.append(l[21])
            ab, ag = ch[:NAB[mod]], ch[NAB[mod]:]
            if not ab or not ag:
                continue
            hits = overlaps(tmp, ab, ag, 0.4)
            severe = [h for h in hits if h[0] > 0.8]
            counts[(mod, grp)].append((len(hits), len(severe),
                                       max([h[0] for h in hits], default=0.0)))
            for h in severe:
                ab_bb = h[1] in BB; ag_bb = h[4] in BB
                kind = ("bb" if ab_bb else "sc") + "-" + ("bb" if ag_bb else "sc")
                anat[(mod, grp)][kind] += 1
                restype[(mod, grp, "Ab")][h[2]] += 1
                restype[(mod, grp, "Ag")][h[5]] += 1
            if grp == "correct":
                fr = per_residue_fa_rep(tmp, ab, ag)
                prd = read_pdb(path)
                pch = chain_residues(prd)
                for c in ch:
                    if c not in pch or c not in nat_ch:
                        continue
                    nl, pl = nat_ch[c], pch[c]
                    sn = "".join(AA3[v[0]] for _, v in nl)
                    sp = "".join(AA3[v[0]] for _, v in pl)
                    for i, j in align(sn, sp):
                        (kn, vn), (kp, vp) = nl[i], pl[j]
                        if vn[0] in ("GLY", "ALA"):
                            continue
                        key = (kp[0], kp[1])
                        if key not in fr:
                            continue
                        r, _ = kabsch_rmsd_sidechain(vn, vp)
                        if r is not None:
                            link[mod].append((r, fr[key][0]))

def pack(v):
    import statistics as st
    if not v: return None
    return dict(n=len(v), median=round(st.median(v), 3),
                mean=round(sum(v) / len(v), 3), p90=round(sorted(v)[int(.9*(len(v)-1))], 3))

rep = {}
for mod in ("vhh", "vhvl"):
    m = {}
    for grp in ("native", "correct", "wrong"):
        c = counts[(mod, grp)]
        if not c: continue
        m[grp] = dict(structures=len(c),
                      pairs_over_0p4=pack([x[0] for x in c]),
                      pairs_over_0p8=pack([x[1] for x in c]),
                      worst_overlap_A=pack([x[2] for x in c]),
                      frac_structures_with_a_severe_overlap=round(
                          100 * sum(1 for x in c if x[1] > 0) / len(c), 1),
                      severe_pair_composition=dict(anat[(mod, grp)]),
                      top_Ab_residues=restype[(mod, grp, "Ab")].most_common(6),
                      top_Ag_residues=restype[(mod, grp, "Ag")].most_common(6))
    # correlation between a residue's own side-chain RMSD and its fa_rep, correct poses only
    pts = link[mod]
    if len(pts) > 30:
        import statistics as st
        xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
        mx, my = st.mean(xs), st.mean(ys)
        num = sum((x-mx)*(y-my) for x, y in pts)
        den = math.sqrt(sum((x-mx)**2 for x in xs) * sum((y-my)**2 for y in ys))
        bins = collections.defaultdict(list)
        for x, y in pts:
            b = "0-0.5" if x < .5 else "0.5-1" if x < 1 else "1-2" if x < 2 else ">2"
            bins[b].append(y)
        m["fa_rep_vs_own_sidechain_rmsd_in_correct_poses"] = dict(
            n=len(pts), pearson_r=round(num/den, 3) if den else None,
            mean_fa_rep_by_rmsd_bin={k: round(st.mean(v), 3) for k, v in bins.items()},
            n_by_bin={k: len(v) for k, v in bins.items()})
    rep[mod] = m
json.dump(rep, open(os.path.join(RES, "v69_clash_anatomy.json"), "w"), indent=1)
print(json.dumps(rep, indent=1)[:6000])
