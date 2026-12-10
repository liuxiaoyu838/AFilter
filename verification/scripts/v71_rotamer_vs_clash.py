"""v71: is a wrong rotamer more likely to become a hard overlap when the backbone is wrong?

v67 found that interface chi1 error is only ~4 points higher in wrong-epitope poses than in
correct ones (17 -> 21 %), while v69/v70 found severe overlaps are 3-6x more frequent. If the
reading "a wrong backbone placement leaves no room for any rotamer" is right, then the SAME
rotamer error should turn into a hard overlap far more often in a wrong pose.

So for every interface residue of every external-test prediction this records two bits --
is its chi1 wrong (|d chi1| > 40 deg vs the native), and does any of its atoms sit in an
inter-chain heavy-atom overlap beyond 0.8 A -- and reports the conditional rates.

    <py39>/bin/python -I v71_rotamer_vs_clash.py
"""
import os, sys, glob, json, math, collections

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
Z2 = os.path.join(ROOT, "_raw", "zip2", "AFilter_final_code&data_2", "AFilter")
RES = os.path.join(ROOT, "_verify", "results")
NAB = {"vhh": 1, "vhvl": 2}
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
BB = {"N", "CA", "C", "O", "OXT"}

from v67_sidechain import (read_pdb, chain_residues, align, chi, dangle, CHI1, AA3,
                           dockq, label, native_interface, kabsch_rmsd_sidechain)


def residue_overlaps(path, ab, ag, cut=0.8):
    """{(chain,resseq): max overlap in A} for residues taking part in an inter-chain overlap."""
    at = collections.defaultdict(list)
    for l in open(path):
        if not l.startswith("ATOM  ") or l[16] not in (" ", "A"):
            continue
        nm = l[12:16].strip()
        el = (l[76:78].strip() or nm[:1])
        if el == "H" or nm.startswith("H") or nm[:1].isdigit():
            continue
        at[l[21]].append((float(l[30:38]), float(l[38:46]), float(l[46:54]),
                          VDW.get(el, 1.70), l[21], int(l[22:26])))
    A = [p for c in ab for p in at.get(c, [])]
    G = [p for c in ag for p in at.get(c, [])]
    hit = {}
    for a in A:
        for g in G:
            dx, dy, dz = a[0] - g[0], a[1] - g[1], a[2] - g[2]
            if abs(dx) > 4.0 or abs(dy) > 4.0 or abs(dz) > 4.0:
                continue
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            ov = a[3] + g[3] - d
            if ov > cut:
                for q in (a, g):
                    k = (q[4], q[5])
                    if ov > hit.get(k, 0.0):
                        hit[k] = ov
    return hit


cells = collections.defaultdict(lambda: collections.Counter())
for mod in ("vhh", "vhvl"):
    base = os.path.join(Z2, f"{mod}_AF3_ML")
    for tid in sorted(os.listdir(base)):
        tdir = os.path.join(base, tid)
        nat_path = os.path.join(tdir, tid + ".pdb")
        if not (os.path.isdir(tdir) and os.path.exists(nat_path)):
            continue
        nat = read_pdb(nat_path)
        nch = chain_residues(nat)
        chains = list(nch)
        ab, ag = chains[:NAB[mod]], chains[NAB[mod]:]
        if not ab or not ag:
            continue
        itf = native_interface(nat_path, ab, ag)
        dq = dockq(os.path.join(tdir, "DockQ_log.csv"))
        for p in sorted(glob.glob(os.path.join(tdir, "AF3_pdb_output_log", "*.pdb"))):
            b = os.path.basename(p)
            stem = b[:-10] if b.endswith("_model.pdb") else b[:-4]
            if stem not in dq:
                continue
            lab = label(*dq[stem])
            if lab is None:
                continue
            prd = read_pdb(p)
            pch = chain_residues(prd)
            pab = [c for c in ab if c in pch]
            pag = [c for c in ag if c in pch]
            if not pab or not pag:
                continue
            ov = residue_overlaps(p, pab, pag, 0.8)
            ov4 = residue_overlaps(p, pab, pag, 0.4)
            for c in chains:
                if c not in pch:
                    continue
                nl, pl = nch[c], pch[c]
                sn = "".join(AA3[v[0]] for _, v in nl)
                sp = "".join(AA3[v[0]] for _, v in pl)
                side = "Ab" if c in ab else "Ag"
                for i, j in align(sn, sp):
                    (kn, vn), (kp, vp) = nl[i], pl[j]
                    if vn[0] in ("GLY", "ALA"):
                        continue
                    if (kn[0], kn[1]) not in itf:
                        continue            # true-interface residues only
                    c1n, c1p = chi(vn[0], vn[1], CHI1), chi(vp[0], vp[1], CHI1)
                    if c1n is None or c1p is None:
                        continue
                    rot = "chi1_wrong" if dangle(c1n, c1p) > 40.0 else "chi1_right"
                    k = (mod, lab, rot)
                    cells[k]["n"] += 1
                    if (kp[0], kp[1]) in ov:
                        cells[k]["severe"] += 1
                    if (kp[0], kp[1]) in ov4:
                        cells[k]["mild"] += 1
                    cells[(mod, lab, rot, side)]["n"] += 1
                    if (kp[0], kp[1]) in ov:
                        cells[(mod, lab, rot, side)]["severe"] += 1

rep = {}
for mod in ("vhh", "vhvl"):
    m = {}
    for lab in ("correct", "wrong"):
        for rot in ("chi1_right", "chi1_wrong"):
            c = cells[(mod, lab, rot)]
            if not c["n"]:
                continue
            m[f"{lab}|{rot}"] = dict(
                residues=c["n"],
                pct_in_overlap_over_0p8=round(100 * c["severe"] / c["n"], 2),
                pct_in_overlap_over_0p4=round(100 * c["mild"] / c["n"], 2))
    # the asymmetry the claim predicts
    try:
        cw = m["correct|chi1_wrong"]["pct_in_overlap_over_0p8"]
        ww = m["wrong|chi1_wrong"]["pct_in_overlap_over_0p8"]
        cr = m["correct|chi1_right"]["pct_in_overlap_over_0p8"]
        wr = m["wrong|chi1_right"]["pct_in_overlap_over_0p8"]
        m["ratios"] = dict(
            wrong_over_correct_given_chi1_wrong=round(ww / cw, 2) if cw else None,
            wrong_over_correct_given_chi1_right=round(wr / cr, 2) if cr else None,
            chi1wrong_over_chi1right_in_correct=round(cw / cr, 2) if cr else None,
            chi1wrong_over_chi1right_in_wrong=round(ww / wr, 2) if wr else None)
    except KeyError:
        pass
    rep[mod] = m
json.dump(rep, open(os.path.join(RES, "v71_rotamer_vs_clash.json"), "w"), indent=1)
print(json.dumps(rep, indent=1))
