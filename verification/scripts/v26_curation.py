"""S0: reproduce the curation cascade from the SAbDab export, and trace the Figure 1B funnel."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, collections
from paths import PREV, save

D=os.path.join(PREV,"new_pdb_data","2nd_need_check_Ab_id")
raw=os.path.join(D,"sabdab_summary_all_raw.tsv")
with open(raw) as fh:
    rows=[r for r in csv.DictReader(fh, delimiter="\t")]
pdbs={r["pdb"] for r in rows}

def lines(p): return sum(1 for _ in open(p))
def entries(p, col=0):
    with open(p) as fh:
        r=csv.reader(fh); hdr=next(r)
        return {x[col] for x in r if x and x[col].strip()}, hdr

nr,_   = entries(os.path.join(D,"SAbDab_max95_non_redundant.csv"))
new,hdr= entries(os.path.join(D,"new_sabdab.csv"))
t1,_   = entries(os.path.join(D,"rcsb_true_1.csv"))
t2,_   = entries(os.path.join(D,"rcsb_true_2.csv"))

# the filter that should reproduce new_sabdab.csv
def ok(r):
    if r["pdb"] not in nr: return False
    try: res=float(r["resolution"])
    except Exception: return False
    if not res<2.8: return False
    at=(r.get("antigen_type") or "").strip().lower()
    if at in ("", "na", "nan", "none"): return False
    parts=[p.strip() for p in at.replace("|",",").split(",") if p.strip()]
    # the authors keep mixed antigens: at least one component protein or peptide
    if not parts or not any(p in ("protein","peptide") for p in parts): return False
    if (r.get("scfv") or "").strip().upper() not in ("FALSE","F","0",""): return False
    return True

repro={r["pdb"] for r in rows if ok(r)}
with open(os.path.join(D,"new_sabdab.csv")) as fh:
    rr=csv.reader(fh); h2=next(rr); arch_rows=[x for x in rr if x]
arch_pdbs={x[0] for x in arch_rows}
sci=[p for p in arch_pdbs if "E+" in p.upper()]

out=dict(
  raw_rows=len(rows), raw_unique_pdb=len(pdbs),
  non_redundant_entries=len(nr), non_redundant_lines=lines(os.path.join(D,"SAbDab_max95_non_redundant.csv")),
  new_sabdab_rows=len(arch_rows), new_sabdab_pdbs=len(arch_pdbs),
  rcsb_true_1_entries=len(t1), rcsb_true_1_lines=lines(os.path.join(D,"rcsb_true_1.csv")),
  rcsb_true_2_entries=len(t2), rcsb_true_2_lines=lines(os.path.join(D,"rcsb_true_2.csv")),
  reproduced_pdbs=len(repro),
  reproduced_and_archived=len(repro & arch_pdbs),
  false_positives=sorted(repro - arch_pdbs)[:20],
  n_false_positives=len(repro - arch_pdbs),
  missed=sorted(arch_pdbs - repro)[:20], n_missed=len(arch_pdbs - repro),
  scientific_notation_ids=sorted(sci),
  antigen_rule="at least one component of antigen_type is protein or peptide")
for k,v in out.items():
    if not isinstance(v,list) or len(v)<12: print(" ", k, "=", v)
save("v26_curation.json", out)
