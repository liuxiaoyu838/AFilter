"""v70: on the SAME 706 structures AF3Score re-scored, does AF3's has_clash flag fire?

`release/AFilter/data/af3_confidence/iptm_{vhh,vhvl}.csv` carries AF3Score's own confidence
fields for every validation structure, has_clash among them. The matching coordinates are in
`_iptm/extract/no_relax_pdb/{vhh,vhvl}/<pdb_id>.pdb`. This measures, on those exact files,
how many inter-chain heavy-atom pairs overlap -- (r_i + r_j) - d, Bondi radii -- and crosses
that against has_clash, ipTM and the label, so the two are never quoted off different sets.

    <py39>/bin/python -I v70_clash_vs_hasclash.py
"""
import os, sys, csv, json, math, collections, statistics as st

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "_verify", "results")
SRC = os.path.join(ROOT, "_iptm", "extract", "no_relax_pdb")
CONF = os.path.join(ROOT, "release", "AFilter", "data", "af3_confidence")
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
BB = {"N", "CA", "C", "O", "OXT"}
sys.path.insert(0, os.path.join(ROOT, "release", "AFilter", "verification", "scripts"))
from chain_roles import assign


def atoms(path):
    out = collections.defaultdict(list)
    for l in open(path):
        if not l.startswith("ATOM  ") or l[16] not in (" ", "A"):
            continue
        nm = l[12:16].strip()
        el = (l[76:78].strip() or nm[:1])
        if el == "H" or nm.startswith("H") or nm[:1].isdigit():
            continue
        out[l[21]].append((float(l[30:38]), float(l[38:46]), float(l[46:54]),
                           VDW.get(el, 1.70), nm))
    return out


def measure(path, ab, ag):
    at = atoms(path)
    A = [p for c in ab for p in at.get(c, [])]
    G = [p for c in ag for p in at.get(c, [])]
    worst, n4, n8, n12, sc = 0.0, 0, 0, 0, 0
    for a in A:
        for g in G:
            dx, dy, dz = a[0] - g[0], a[1] - g[1], a[2] - g[2]
            if abs(dx) > 4.0 or abs(dy) > 4.0 or abs(dz) > 4.0:
                continue
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            ov = a[3] + g[3] - d
            if ov > worst:
                worst = ov
            if ov > 0.4: n4 += 1
            if ov > 0.8:
                n8 += 1
                if a[4] not in BB or g[4] not in BB: sc += 1
            if ov > 1.2: n12 += 1
    return worst, n4, n8, n12, sc


rows_out, errs = [], []
for mod in ("vhh", "vhvl"):
    recs = list(csv.DictReader(open(os.path.join(CONF, f"iptm_{mod}.csv"))))
    for r in recs:
        p = os.path.join(SRC, mod, r["pdb_id"] + ".pdb")
        if not os.path.exists(p):
            errs.append((mod, r["pdb_id"], "no pdb")); continue
        try:
            ab, ag, _ = assign(p)
            w, n4, n8, n12, sc = measure(p, ab, ag)
            rows_out.append(dict(modality=mod, pdb_id=r["pdb_id"], pdb=r["pdb"],
                                 label=int(r["label"]), source=r["source"],
                                 has_clash=float(r["has_clash"]),
                                 iptm=float(r["iptm_abag_max"]),
                                 dockq=(float(r["DockQ"]) if r["DockQ"] else None),
                                 worst_overlap_A=round(w, 3), n_over_0p4=n4,
                                 n_over_0p8=n8, n_over_1p2=n12, n_over_0p8_sidechain=sc))
        except Exception as e:
            errs.append((mod, r["pdb_id"], repr(e)[:120]))


def pack(v):
    if not v: return None
    s = sorted(v)
    return dict(n=len(v), median=round(st.median(v), 3), mean=round(sum(v)/len(v), 3),
                p90=round(s[int(.9*(len(s)-1))], 3), max=round(max(v), 3))


rep = {"structures_measured": len(rows_out), "errors": errs[:20], "n_errors": len(errs),
       "has_clash_values": dict(collections.Counter(r["has_clash"] for r in rows_out))}
for mod in ("vhh", "vhvl"):
    m = {}
    groups = {
        "experimental": [r for r in rows_out if r["modality"] == mod and r["source"] == "experimental"],
        "AF3_correct": [r for r in rows_out if r["modality"] == mod and r["source"] == "AF3" and r["label"] == 1],
        "AF3_wrong":   [r for r in rows_out if r["modality"] == mod and r["source"] == "AF3" and r["label"] == 0],
    }
    for g, sub in groups.items():
        if not sub: continue
        m[g] = dict(n=len(sub),
                    worst_overlap_A=pack([r["worst_overlap_A"] for r in sub]),
                    pairs_over_0p4=pack([r["n_over_0p4"] for r in sub]),
                    pairs_over_0p8=pack([r["n_over_0p8"] for r in sub]),
                    pct_with_overlap_over_0p8=round(100*sum(1 for r in sub if r["n_over_0p8"] > 0)/len(sub), 1),
                    pct_with_overlap_over_1p2=round(100*sum(1 for r in sub if r["n_over_1p2"] > 0)/len(sub), 1),
                    pct_of_severe_pairs_involving_a_sidechain=(
                        round(100*sum(r["n_over_0p8_sidechain"] for r in sub)
                              / max(1, sum(r["n_over_0p8"] for r in sub)), 1)),
                    has_clash_nonzero=sum(1 for r in sub if r["has_clash"] != 0.0),
                    iptm_median=round(st.median([r["iptm"] for r in sub]), 3))
    # does the overlap count separate correct from wrong on these same rows?
    af3 = [r for r in rows_out if r["modality"] == mod and r["source"] == "AF3"]
    if af3:
        y = [r["label"] for r in af3]
        for nm, sc in (("worst_overlap_A", [-r["worst_overlap_A"] for r in af3]),
                       ("n_over_0p8", [-r["n_over_0p8"] for r in af3]),
                       ("iptm", [r["iptm"] for r in af3]),
                       ("has_clash", [-r["has_clash"] for r in af3])):
            P = [s for s, l in zip(sc, y) if l == 1]
            N = [s for s, l in zip(sc, y) if l == 0]
            if P and N:
                w = sum(1.0 if a > b else 0.5 if a == b else 0.0 for a in P for b in N)
                m.setdefault("auc_on_these_rows", {})[nm] = round(w/(len(P)*len(N)), 4)
        m["auc_on_these_rows"]["n_pos"] = sum(y)
        m["auc_on_these_rows"]["n_neg"] = len(y) - sum(y)
    rep[mod] = m
json.dump(dict(report=rep, rows=rows_out), open(os.path.join(RES, "v70_clash_vs_hasclash.json"), "w"), indent=1)
print(json.dumps(rep, indent=1))
