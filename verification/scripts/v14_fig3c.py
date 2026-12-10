"""Figure 3C: classifier AUC distributions, and the Random Forest vs GBDT significance claim."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, statistics, random
import numpy as np
from scipy.stats import mannwhitneyu
from paths import RES, save

SRC={"vhh": os.path.join(RES,"figure_source","Fig2_MLs_AUC_for_VHH_Ag__1.csv"),
     "vhvl":os.path.join(RES,"figure_source","Fig2_MLs_AUC_for_VHVL_Ag__1.csv")}
out={}
for m,p in SRC.items():
    with open(p) as fh:
        r=csv.reader(fh); hdr=next(r)
        cols={h:[] for h in hdr}
        for row in r:
            for h,v in zip(hdr,row):
                if v.strip(): cols[h].append(float(v))
    means={h:statistics.mean(v) for h,v in cols.items()}
    order=sorted(means.items(), key=lambda kv:-kv[1])
    rf=np.array(cols["RandomForest"]); gb=np.array(cols["GBDT"])
    p_full=mannwhitneyu(rf,gb,alternative="two-sided").pvalue
    rng=random.Random(0); ps=[]
    for _ in range(2000):
        a=rng.sample(list(rf),100); b=rng.sample(list(gb),100)
        ps.append(mannwhitneyu(a,b,alternative="two-sided").pvalue)
    out[m]=dict(replicates=len(rf), classifiers={h:round(v,4) for h,v in order},
                ranking=[h for h,_ in order],
                p_rf_vs_gbdt_full=p_full,
                p_median_at_n100=round(statistics.median(ps),4),
                pct_of_n100_draws_significant=round(100*sum(1 for x in ps if x<0.05)/len(ps),1))
    print(m, "n=",len(rf), "| ranking:", out[m]["ranking"])
    print("   means:", out[m]["classifiers"])
    print("   RF vs GBDT: p(full n=%d)=%.3g | median p at n=100 = %.3f | %.1f%% of draws p<0.05"
          % (len(rf), p_full, out[m]["p_median_at_n100"], out[m]["pct_of_n100_draws_significant"]))
save("v14_fig3c.json", out)
