"""How Figures 1D and 1E split conformations into "failed" and "successful".

The Methods say the descriptive panels use "the simpler binary contrast DockQ > 0.49
versus DockQ <= 0.49". The plotted group sizes say otherwise: they are the benchmark
conformations under the SAME joint labelling used for training, with the ambiguity gap
left out. Figure 1E matches exactly in both modalities; Figure 1D is the same grouping
with the conformations that have no usable CDR measurement dropped.

    Figure 1E nanobody   386 successful / 628 failed     benchmark, joint rule, gap out
    Figure 1E antibody   664 successful / 1007 failed    the same, duplicate rows kept
    Figure 1D nanobody   386 successful / 583 failed     45 failed conformations dropped
    Figure 1D antibody   655 successful / 971 failed     9 and 36 dropped

The antibody table holds 30 duplicated rows (PDB entry 8qrg; see v02_fig1c).
DockQ > 0.49 alone would give 388/647 and 711/1029 -- neither matches.
"""
import sys, os, csv, re, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import PREV, save

HERE = os.path.dirname(os.path.abspath(__file__))
DEP  = os.path.abspath(os.path.join(HERE, "..", ".."))
FS   = os.path.join(DEP, "data", "figure_source")
CHECK = os.path.join(PREV, "4_checked", "unsplit_final_dataset")

def plotted(fname):
    rows = list(csv.reader(open(os.path.join(FS, fname))))
    hdr, body = rows[0], rows[1:]
    n = [sum(1 for r in body if j < len(r) and r[j].strip()) for j in range(len(hdr))]
    g = collections.OrderedDict()
    for h, c in zip(hdr, n): g.setdefault(h.strip().lower()[:4], c)
    return g

def archive_groups(mod):
    rows = []
    with open(os.path.join(DEP, "data", "dockq_rmsd", "%s_RMSD_DockQ_Energies.csv" % mod)) as fh:
        for line in fh:
            p = line.strip().split(",")
            if len(p) < 10: continue
            kv = dict(zip(p[1::2], p[2::2]))
            rows.append((p[0], float(kv["DockQ_score"]), float(kv["iRMSD_score"])))
    rej = {l.strip().split("_")[0] for l in open(os.path.join(CHECK, "RCSB_AF3_%s_log.csv" % mod)) if l.strip()}
    bench = [(d, r) for n, d, r in rows if n.split("_")[0] not in rej]
    joint_c = sum(1 for d, r in bench if d > 0.49 and r <  2.0)
    joint_i = sum(1 for d, r in bench if d <= 0.40 and r >= 2.0)
    dq_c    = sum(1 for d, r in bench if d > 0.49)
    return dict(benchmark_rows=len(bench), joint_correct=joint_c, joint_incorrect=joint_i,
                gap=len(bench) - joint_c - joint_i,
                dockq_only_gt049=dq_c, dockq_only_le049=len(bench) - dq_c)

out = {}
PANELS = {"vhh":  {"1D": "Fig2_Nbs_CDRs_RMSD_analysis__Data_1.csv", "1E": "vhh_Ag_RMSD__Data_1.csv"},
          "vhvl": {"1D": "Fig2_Abs_CDRs_RMSD_analysis__Data_1.csv", "1E": "vhvl_Ag_RMSD__Data_1.csv"}}
for mod in ("vhh", "vhvl"):
    a = archive_groups(mod)
    rec = {"archive": a, "panels": {}}
    for panel, f in PANELS[mod].items():
        g = plotted(f)
        succ = g.get("succ", 0); fail = g.get("fail", 0)
        rec["panels"][panel] = {"successful": succ, "failed": fail,
                                "matches_joint": (succ == a["joint_correct"] and fail == a["joint_incorrect"]),
                                "matches_dockq_only": (succ == a["dockq_only_gt049"] and fail == a["dockq_only_le049"])}
    out[mod] = rec
    print("%-5s benchmark rows %4d | joint %4d correct / %4d incorrect / %3d gap | DockQ-only %4d / %4d"
          % (mod, a["benchmark_rows"], a["joint_correct"], a["joint_incorrect"], a["gap"],
             a["dockq_only_gt049"], a["dockq_only_le049"]))
    for panel, v in rec["panels"].items():
        print("      Figure %s plotted %4d successful / %4d failed | joint: %-5s | DockQ-only: %s"
              % (panel, v["successful"], v["failed"], v["matches_joint"], v["matches_dockq_only"]))
save("v83_descriptive_groups.json", out)
