"""Figures 1D and 1E: CDR-loop and antigen-side interface RMSD, failed against successful.

The manuscript states a two-sided Mann-Whitney U test, so that is what is computed here; an
earlier version of this script passed alternative="greater" and the reported p values were
therefore one-sided, exactly half of these.

The rank-biserial correlation is reported beside each p value. With 969 and 1,626
conformations the test resolves median shifts of 0.02 A, far below the coordinate precision
of the reference structures, so significance alone says little about which CDRs matter.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, statistics
from scipy.stats import mannwhitneyu
from paths import RES, save

FS=os.path.join(RES,"figure_source")
CDR={"vhh":("Fig2_Nbs_CDRs_RMSD_analysis__Data_1.csv",["HCDR1","HCDR2","HCDR3"]),
     "vhvl":("Fig2_Abs_CDRs_RMSD_analysis__Data_1.csv",["HCDR1","HCDR2","HCDR3","LCDR1","LCDR2","LCDR3"])}
AG={"vhh":"vhh_Ag_RMSD__Data_1.csv","vhvl":"vhvl_Ag_RMSD__Data_1.csv"}

def cols(p):
    with open(p) as fh:
        r=csv.reader(fh); hdr=next(r); data=[[] for _ in hdr]
        for row in r:
            for i,v in enumerate(row):
                v=v.strip()
                if v:
                    try: data[i].append(float(v))
                    except ValueError: pass
    return hdr,data

out={}
for m,(fn,names) in CDR.items():
    hdr,data=cols(os.path.join(FS,fn))
    o={}
    for k,name in enumerate(names):
        f,s=data[2*k],data[2*k+1]
        if not f or not s: continue
        o[name]=dict(n_failed=len(f), n_successful=len(s),
                     median_failed=round(statistics.median(f),2),
                     median_successful=round(statistics.median(s),2),
                     median_shift=round(statistics.median(f)-statistics.median(s),2),
                     p=float(mannwhitneyu(f,s,alternative="two-sided").pvalue),
                     rank_biserial=round(2*float(mannwhitneyu(f,s,alternative="two-sided").statistic)
                                         /(len(f)*len(s))-1, 2))
        print(f"{m} {name:6s} failed {o[name]['median_failed']:5.2f} vs successful "
              f"{o[name]['median_successful']:5.2f}  shift {o[name]['median_shift']:5.2f}  "
              f"r={o[name]['rank_biserial']:5.2f}  p={o[name]['p']:.3g}  (n {len(f)}/{len(s)})")
    hdr2,d2=cols(os.path.join(FS,AG[m]))
    f,s=d2[0],d2[1]
    o["antigen_interface"]=dict(n_failed=len(f), n_successful=len(s),
        median_failed=round(statistics.median(f),2),
        median_successful=round(statistics.median(s),2),
        median_shift=round(statistics.median(f)-statistics.median(s),2),
        p=float(mannwhitneyu(f,s,alternative="two-sided").pvalue),
        rank_biserial=round(2*float(mannwhitneyu(f,s,alternative="two-sided").statistic)
                            /(len(f)*len(s))-1, 2))
    print(f"{m} antigen median shift {o['antigen_interface']['median_shift']:.2f} "
          f"Å  r={o['antigen_interface']['rank_biserial']:.2f}  p={o['antigen_interface']['p']:.3g}")
    out[m]=o
save("v07_fig1de.json", out)
