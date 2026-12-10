"""S6: rebuild both modelling matrices from the per-term energy tables.

Checks whether each of the 36 features is the per-residue MEAN (<side>_avg) or the
SUM over interface contact residues (<side>_total).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv
from paths import LAST, MATRIX, TERMS, save

out={}
for m in ("vhh","vhvl"):
    edir=os.path.join(LAST,"8_data_analysis",m,f"{m}_energies")
    avg={}; tot={}
    for side in ("Ab","Ag"):
        for t in TERMS:
            f=os.path.join(edir,f"{m}_{side}_{t}.csv")
            with open(f) as fh:
                for row in csv.reader(fh):
                    if len(row)<5: continue
                    key=row[0]; col=f"{m}_{side}_{t}"
                    avg.setdefault(key,{})[col]=float(row[2])
                    tot.setdefault(key,{})[col]=float(row[4])
    with open(MATRIX[m]) as fh:
        rows=[r for r in csv.DictReader(fh)]
    feats=[c for c in rows[0] if c.startswith(f"{m}_Ab_") or c.startswith(f"{m}_Ag_")]
    n=hit_avg=hit_tot=miss=0
    nz=nz_avg=nz_tot=0
    worst_tot=0.0
    for r in rows:
        k=r["pdb_id"]
        if k not in tot: miss+=1; continue
        for c in feats:
            v=float(r[c]); n+=1
            a=avg[k].get(c); s=tot[k].get(c)
            if a is not None and abs(v-a)<=1e-6*max(1,abs(a)): hit_avg+=1
            ok_a = a is not None and abs(v-a)<=1e-6*max(1,abs(a))
            ok_s = s is not None and abs(v-s)<=1e-6*max(1,abs(s))
            if ok_s: hit_tot+=1; worst_tot=max(worst_tot,abs(v-s))
            if s not in (None,0.0) and a!=s:      # cells where the two differ at all
                nz+=1
                if ok_a: nz_avg+=1
                if ok_s: nz_tot+=1
    out[m]=dict(cells=n, pct_match_total=round(100*hit_tot/n,3), pct_match_avg=round(100*hit_avg/n,3),
                worst_abs_diff_vs_total=worst_tot, rows_without_energy_tables=miss, features=len(feats),
                cells_where_avg_differs_from_total=nz,
                pct_of_those_matching_total=round(100*nz_tot/nz,3) if nz else None,
                pct_of_those_matching_avg=round(100*nz_avg/nz,3) if nz else None)
    print(m, out[m])
print("total cells:", sum(v["cells"] for v in out.values()))
save("v09_matrix_rebuild.json", out)
