"""Figure 1C: AF3 docking quality on the benchmark set the text describes.

The archived DockQ tables cover every predicted conformation. The text and Figure 1B describe
69 and 116 pairs; the extra entries are the ones the missing-residue check rejected.

The panel's two shaded boxes are JOINT regions, not DockQ-only cuts:
    incorrect = DockQ <= 0.40 and iRMSD >= 2.0 A      (pink)
    correct   = DockQ >  0.49 and iRMSD <  2.0 A      (blue)
Anything else is the ambiguity gap and is excluded from labelling. Counting the pink box
as DockQ <= 0.40 alone, as an earlier version of this script did, overstates it by 0.3
points for the nanobody panel.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import re, collections
from paths import PREV, LAST, save

PAIR=re.compile(r"^(.+?)_Abseq(\d+)-(\d+)---Agseq(\d+)-(\d+)_")
CHECK=os.path.join(PREV,"4_checked","unsplit_final_dataset")

def scores(tag):
    out={}
    with open(os.path.join(PREV,"6_dockq",f"{tag}_dockq_score")) as fh:
        for line in fh:
            p=line.rstrip("\n").split(";")
            if len(p)<9: continue
            out[p[0][:-5]]=dict(DockQ=float(p[2]),F1=float(p[4]),iRMSD=float(p[6]),LRMSD=float(p[8]))
    return out

def rejected(tag):
    f=os.path.join(CHECK,f"RCSB_AF3_{tag}_log.csv")
    s=set()
    for l in open(f):
        l=l.strip()
        if l: s.add(l.split("_")[0])
    return s

out={}
for tag,want_pairs,want_conf in (("vhh",69,1035),("vhvl",116,1740)):
    sc=scores(tag); rej=rejected(tag)
    by_pair=collections.defaultdict(list)
    for k,v in sc.items():
        m=PAIR.match(k); by_pair[m.group(0)[:-1]].append(v)
    pdbs={k.split("_")[0] for k in by_pair}
    keep={p:v for p,v in by_pair.items() if p.split("_")[0] not in rej}
    conf=[v for vs in keep.values() for v in vs]
    succ=sum(1 for v in conf if v["DockQ"]>0.49 and v["iRMSD"]<2.0)
    low =sum(1 for v in conf if v["DockQ"]<=0.40 and v["iRMSD"]>=2.0)
    gap =len(conf)-succ-low
    allc=[v for vs in by_pair.values() for v in vs]
    out[tag]=dict(
        archived_pairs=len(by_pair), archived_pdbs=len(pdbs), archived_conformations=len(allc),
        rejected_pdbs=len(rej), rejected_list=sorted(rej),
        benchmark_pairs=len(keep), benchmark_pdbs=len({p.split('_')[0] for p in keep}),
        benchmark_conformations=len(conf),
        expected_pairs=want_pairs, expected_conformations=want_conf,
        pct_success=round(100*succ/len(conf),1), pct_dockq_le_040=round(100*low/len(conf),1),
        as_published_pct_success=round(100*sum(1 for v in allc if v["DockQ"]>0.49 and v["iRMSD"]<2.0)/len(allc),1),
        pct_excluded=round(100*gap/len(conf),1), excluded=gap,
        as_published_pct_le_040=round(100*sum(1 for v in allc if v["DockQ"]<=0.40 and v["iRMSD"]>=2.0)/len(allc),1))
    o=out[tag]
    print(tag, "archived", o["archived_pairs"],"pairs /",o["archived_conformations"],"conf",
          "| rejected pdbs", o["rejected_pdbs"],
          "-> benchmark", o["benchmark_pairs"],"pairs /",o["benchmark_conformations"],"conf",
          "| success", o["pct_success"],"% (published", o["as_published_pct_success"],"%)",
          "| <=0.40", o["pct_dockq_le_040"],"% (published", o["as_published_pct_le_040"],"%)")

# ---------------------------------------------------------------------------
# What the panel actually prints comes from the RMSD/DockQ/energies table, which for the
# antibody set holds 1,860 rows for 1,830 distinct predictions: PDB entry 8qrg's 30
# predictions each appear twice, superposed on two reference copies, so DockQ, iRMSD and
# every energy term agree and only the global RMSD differs. Counted over that table as it
# stands the panel's four printed values reproduce exactly.
import glob
for tag in ("vhh","vhvl"):
    f=os.path.join(LAST,"7_energies","%s_RMSD_DockQ_Energies.csv"%tag)
    if not os.path.exists(f):
        f=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","data","dockq_rmsd","%s_RMSD_DockQ_Energies.csv"%tag)
    rows=[]
    for line in open(f):
        p_=line.strip().split(",")
        if len(p_)<10: continue
        kv=dict(zip(p_[1::2],p_[2::2]))
        rows.append((p_[0], float(kv["DockQ_score"]), float(kv["iRMSD_score"])))
    uniq={}
    for n,d,r in rows: uniq.setdefault(n,(d,r))
    def pair(data):
        n=len(data)
        c=sum(1 for d,r in data if d>0.49 and r<2.0)
        i=sum(1 for d,r in data if d<=0.40 and r>=2.0)
        return dict(n=n, correct=c, incorrect=i,
                    pct_correct=round(100*c/n,1), pct_incorrect=round(100*i/n,1))
    out[tag]["panel_as_printed"]   = pair([(d,r) for _,d,r in rows])
    out[tag]["panel_deduplicated"] = pair(list(uniq.values()))
    out[tag]["duplicate_rows"]     = len(rows)-len(uniq)
    print(tag, "panel as printed", out[tag]["panel_as_printed"]["pct_incorrect"], "/",
          out[tag]["panel_as_printed"]["pct_correct"], "| deduplicated",
          out[tag]["panel_deduplicated"]["pct_incorrect"], "/",
          out[tag]["panel_deduplicated"]["pct_correct"],
          "| duplicate rows", out[tag]["duplicate_rows"])

save("v02_fig1c.json", out)
