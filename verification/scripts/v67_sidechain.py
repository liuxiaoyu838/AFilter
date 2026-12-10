"""v67: when AF3 docks to the correct epitope, are its interface side chains correct?

The external test targets ({vhh,vhvl}_AF3_ML/<id>/) ship the experimental structure as
<id>.pdb with the SAME chain ids as the predictions, so chains pair directly and residues
pair by global sequence alignment (the crystal often carries CH1/CL the prediction lacks).

Interface residues are defined ON THE NATIVE with the archive's own rule (pdb2sql, any
inter-chain heavy-atom pair within 6 A), i.e. the true epitope/paratope, then mapped onto
the prediction. For every mapped residue that has a side chain we measure

  chi1 / chi2 recovery   |delta chi| <= 40 deg, with 180-deg symmetry for ASP/GLU/PHE/TYR chi2
  local side-chain RMSD  superpose the residue's own N,CA,C, then RMSD over side-chain
                         heavy atoms (excludes N,CA,C,O) -- isolates rotamer error from
                         docking error, so a correctly docked pose can still score badly

Controls: the same residues' non-interface counterparts on the same chains, and the same
metrics computed on wrong predictions. Samples are split by the archive's own DockQ_log.csv
with the manuscript's labels (correct: DockQ > 0.49; wrong: DockQ <= 0.40).

    <py39>/bin/python -I v67_sidechain.py
"""
import os, sys, glob, json, math, collections

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
Z2 = os.path.join(ROOT, "_raw", "zip2", "AFilter_final_code&data_2", "AFilter")
RES = os.path.join(ROOT, "_verify", "results"); os.makedirs(RES, exist_ok=True)
NAB = {"vhh": 1, "vhvl": 2}

AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
       'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
       'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
CHI1 = {'ARG':('N','CA','CB','CG'),'ASN':('N','CA','CB','CG'),'ASP':('N','CA','CB','CG'),
        'CYS':('N','CA','CB','SG'),'GLN':('N','CA','CB','CG'),'GLU':('N','CA','CB','CG'),
        'HIS':('N','CA','CB','CG'),'ILE':('N','CA','CB','CG1'),'LEU':('N','CA','CB','CG'),
        'LYS':('N','CA','CB','CG'),'MET':('N','CA','CB','CG'),'PHE':('N','CA','CB','CG'),
        'PRO':('N','CA','CB','CG'),'SER':('N','CA','CB','OG'),'THR':('N','CA','CB','OG1'),
        'TRP':('N','CA','CB','CG'),'TYR':('N','CA','CB','CG'),'VAL':('N','CA','CB','CG1')}
CHI2 = {'ARG':('CA','CB','CG','CD'),'ASN':('CA','CB','CG','OD1'),'ASP':('CA','CB','CG','OD1'),
        'GLN':('CA','CB','CG','CD'),'GLU':('CA','CB','CG','CD'),'HIS':('CA','CB','CG','ND1'),
        'ILE':('CA','CB','CG1','CD1'),'LEU':('CA','CB','CG','CD1'),'LYS':('CA','CB','CG','CD'),
        'MET':('CA','CB','CG','SD'),'PHE':('CA','CB','CG','CD1'),'PRO':('CA','CB','CG','CD'),
        'TRP':('CA','CB','CG','CD1'),'TYR':('CA','CB','CG','CD1')}
SYM2 = {'ASP','GLU','PHE','TYR'}          # chi2 is 180-deg periodic
BB = {'N','CA','C','O','OXT'}
TOL = 40.0


def read_pdb(path):
    """OrderedDict[(chain, resseq, icode)] -> (resname, {atom: (x,y,z)}), heavy atoms only."""
    out = collections.OrderedDict()
    for l in open(path):
        if not l.startswith("ATOM  "):
            continue
        if l[16] not in (" ", "A"):
            continue
        name = l[12:16].strip()
        el = (l[76:78].strip() or name[:1])
        if el == "H" or name.startswith("H") or name[:1].isdigit():
            continue
        rn = l[17:20].strip()
        if rn not in AA3:
            continue
        key = (l[21], int(l[22:26]), l[26])
        if key not in out:
            out[key] = (rn, {})
        out[key][1][name] = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    return out


def chain_residues(res):
    ch = collections.OrderedDict()
    for k, v in res.items():
        ch.setdefault(k[0], []).append((k, v))
    return ch


def align(a, b):
    """Needleman-Wunsch on one-letter sequences; returns list of (i, j) matched pairs."""
    n, m = len(a), len(b)
    GAP, MIS, MAT = -2, -1, 2
    sc = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        sc[i][0] = sc[i - 1][0] + GAP
    for j in range(1, m + 1):
        sc[0][j] = sc[0][j - 1] + GAP
    for i in range(1, n + 1):
        ai = a[i - 1]; row = sc[i]; prev = sc[i - 1]
        for j in range(1, m + 1):
            row[j] = max(prev[j - 1] + (MAT if ai == b[j - 1] else MIS),
                         prev[j] + GAP, row[j - 1] + GAP)
    i, j, pairs = n, m, []
    while i > 0 and j > 0:
        d = sc[i - 1][j - 1] + (MAT if a[i - 1] == b[j - 1] else MIS)
        if sc[i][j] == d:
            if a[i - 1] == b[j - 1]:
                pairs.append((i - 1, j - 1))
            i -= 1; j -= 1
        elif sc[i][j] == sc[i - 1][j] + GAP:
            i -= 1
        else:
            j -= 1
    return pairs[::-1]


def dihedral(p0, p1, p2, p3):
    b0 = [p0[i] - p1[i] for i in range(3)]
    b1 = [p2[i] - p1[i] for i in range(3)]
    b2 = [p3[i] - p2[i] for i in range(3)]
    n1 = math.sqrt(sum(x * x for x in b1))
    if n1 < 1e-8:
        return None
    b1 = [x / n1 for x in b1]
    v = [b0[i] - sum(b0[k] * b1[k] for k in range(3)) * b1[i] for i in range(3)]
    w = [b2[i] - sum(b2[k] * b1[k] for k in range(3)) * b1[i] for i in range(3)]
    x = sum(v[i] * w[i] for i in range(3))
    cr = [b1[1] * v[2] - b1[2] * v[1], b1[2] * v[0] - b1[0] * v[2], b1[0] * v[1] - b1[1] * v[0]]
    y = sum(cr[i] * w[i] for i in range(3))
    if abs(x) < 1e-12 and abs(y) < 1e-12:
        return None
    return math.degrees(math.atan2(y, x))


def chi(rn, at, table):
    spec = table.get(rn)
    if not spec or any(a not in at for a in spec):
        return None
    return dihedral(*[at[a] for a in spec])


def dangle(x, y, sym=False):
    d = abs((x - y + 180.0) % 360.0 - 180.0)
    if sym:
        d = min(d, abs(180.0 - d))
    return d


def kabsch_rmsd_sidechain(nat, prd):
    """Superpose prd's N,CA,C onto nat's, then RMSD over shared side-chain heavy atoms."""
    rn, a_nat = nat; _, a_prd = prd
    core = [c for c in ("N", "CA", "C") if c in a_nat and c in a_prd]
    side = sorted(set(a_nat) & set(a_prd) - BB)
    if len(core) < 3 or not side:
        return None, 0
    P = [a_prd[c] for c in core]; Q = [a_nat[c] for c in core]
    cp = [sum(p[i] for p in P) / len(P) for i in range(3)]
    cq = [sum(q[i] for q in Q) / len(Q) for i in range(3)]
    P0 = [[p[i] - cp[i] for i in range(3)] for p in P]
    Q0 = [[q[i] - cq[i] for i in range(3)] for q in Q]
    H = [[sum(P0[k][r] * Q0[k][c] for k in range(len(P0))) for c in range(3)] for r in range(3)]
    import numpy as np
    U, S, Vt = np.linalg.svd(np.array(H))
    d = 1.0 if np.linalg.det(Vt.T @ U.T) > 0 else -1.0
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    tot = 0.0
    for nm in side:
        v = np.array(a_prd[nm]) - np.array(cp)
        q = R @ v + np.array(cq)
        tot += float(((q - np.array(a_nat[nm])) ** 2).sum())
    return math.sqrt(tot / len(side)), len(side)


def native_interface(path, ab, ag):
    from pdb2sql import interface
    itf = interface(path)
    hit = set()
    for a in ab:
        for g in ag:
            c = itf.get_contact_residues(cutoff=6, chain1=a, chain2=g)
            for ch in (a, g):
                for q in c.get(ch, []):
                    hit.add((q[0], int(q[1])))
    return hit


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
    if d > 0.49 and ir < 2.0:
        return "correct"
    if d <= 0.40 and ir >= 2.0:
        return "wrong"
    return None


def stats(v):
    if not v:
        return None
    s = sorted(v); n = len(s)
    q = lambda f: s[min(n - 1, int(f * (n - 1) + 0.5))]
    return dict(n=n, median=round(q(0.5), 4), mean=round(sum(s) / n, 4),
                iqr=[round(q(0.25), 4), round(q(0.75), 4)])


def main():
    report = {}
    for mod in ("vhh", "vhvl"):
        base = os.path.join(Z2, f"{mod}_AF3_ML")
        tdirs = sorted(d for d in os.listdir(base)
                       if os.path.isdir(os.path.join(base, d))
                       and os.path.exists(os.path.join(base, d, d + ".pdb"))
                       and os.path.isdir(os.path.join(base, d, "AF3_pdb_output_log")))
        pool = collections.defaultdict(lambda: collections.defaultdict(list))
        per_target = {}
        for tid in tdirs:
            tdir = os.path.join(base, tid)
            nat_path = os.path.join(tdir, tid + ".pdb")
            nat = read_pdb(nat_path)
            nch = chain_residues(nat)
            chains = list(nch)
            ab, ag = chains[:NAB[mod]], chains[NAB[mod]:]
            if not ab or not ag:
                continue
            itf = native_interface(nat_path, ab, ag)
            dq = dockq(os.path.join(tdir, "DockQ_log.csv"))
            tstat = collections.defaultdict(lambda: collections.defaultdict(list))
            for p in sorted(glob.glob(os.path.join(tdir, "AF3_pdb_output_log", "*.pdb"))):
                stem = os.path.basename(p)[:-10] if os.path.basename(p).endswith("_model.pdb") \
                    else os.path.basename(p)[:-4]
                if stem not in dq:
                    continue
                lab = label(*dq[stem])
                if lab is None:
                    continue
                prd = read_pdb(p)
                pch = chain_residues(prd)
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
                        zone = "interface" if (kn[0], kn[1]) in itf else "elsewhere"
                        c1n, c1p = chi(vn[0], vn[1], CHI1), chi(vp[0], vp[1], CHI1)
                        if c1n is not None and c1p is not None:
                            ok = 1.0 if dangle(c1n, c1p) <= TOL else 0.0
                            for tgt in (pool, tstat):
                                tgt[(lab, zone, side)]["chi1"].append(ok)
                                tgt[(lab, zone, "both")]["chi1"].append(ok)
                        c2n, c2p = chi(vn[0], vn[1], CHI2), chi(vp[0], vp[1], CHI2)
                        if c2n is not None and c2p is not None:
                            ok2 = 1.0 if dangle(c2n, c2p, vn[0] in SYM2) <= TOL else 0.0
                            for tgt in (pool, tstat):
                                tgt[(lab, zone, side)]["chi2"].append(ok2)
                                tgt[(lab, zone, "both")]["chi2"].append(ok2)
                            if c1n is not None and c1p is not None:
                                both = 1.0 if (ok and ok2) else 0.0
                                for tgt in (pool, tstat):
                                    tgt[(lab, zone, side)]["chi12"].append(both)
                                    tgt[(lab, zone, "both")]["chi12"].append(both)
                        r, k = kabsch_rmsd_sidechain(vn, vp)
                        if r is not None:
                            for tgt in (pool, tstat):
                                tgt[(lab, zone, side)]["scrmsd"].append(r)
                                tgt[(lab, zone, "both")]["scrmsd"].append(r)
            key = ("correct", "interface", "both")
            if tstat[key]["chi1"]:
                per_target[tid] = dict(
                    n_interface_residues_scored=len(tstat[key]["chi1"]),
                    chi1_recovery=round(100 * sum(tstat[key]["chi1"]) / len(tstat[key]["chi1"]), 1),
                    sidechain_rmsd_median=stats(tstat[key]["scrmsd"])["median"])
        out = {}
        for (lab, zone, side), d in sorted(pool.items(), key=lambda x: str(x[0])):
            rec = {}
            for m in ("chi1", "chi2", "chi12"):
                if d[m]:
                    rec[m + "_recovery_pct"] = round(100 * sum(d[m]) / len(d[m]), 1)
                    rec[m + "_n"] = len(d[m])
            if d["scrmsd"]:
                rec["sidechain_rmsd"] = stats(d["scrmsd"])
                edges = [0, .25, .5, .75, 1, 1.5, 2, 2.5, 3]
                h = [0] * (len(edges))
                for x in d["scrmsd"]:
                    k = len(edges) - 1
                    for i in range(len(edges) - 1):
                        if x < edges[i + 1]:
                            k = i; break
                    h[k] += 1
                rec["sidechain_rmsd_hist"] = dict(edges=edges + ["inf"], counts=h)
                rec["frac_rmsd_gt_1A"] = round(
                    100 * sum(1 for x in d["scrmsd"] if x > 1.0) / len(d["scrmsd"]), 1)
                rec["frac_rmsd_gt_2A"] = round(
                    100 * sum(1 for x in d["scrmsd"] if x > 2.0) / len(d["scrmsd"]), 1)
            out[f"{lab}|{zone}|{side}"] = rec
        report[mod] = dict(targets=len(tdirs), pooled=out, per_target_correct_interface=per_target)
    json.dump(report, open(os.path.join(RES, "v67_sidechain.json"), "w"), indent=1)
    print(json.dumps({m: r["pooled"] for m, r in report.items()}, indent=1)[:4000])


if __name__ == "__main__":
    main()
