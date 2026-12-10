"""S6/labels: matrix composition, the label rule, and the AF3 success rate."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, re, collections
from paths import MATRIX, save

out={}
for m,path in MATRIX.items():
    with open(path) as fh:
        r=csv.DictReader(fh); rows=[x for x in r]
    src=collections.Counter()
    for x in rows:
        i=x["pdb_id"]
        src["AlphaFold3" if "_AlphaFold3_" in i else ("SAbDab" if "_SAbDab_" in i else
            ("rcsb" if "_rcsb_" in i else "other"))]+=1
    # label rule: positive DockQ>0.49 and iRMSD<2.0 ; negative DockQ<=0.40 and iRMSD>=2.0
    # (AND on both sides: a pose is labelled only when the two measures agree -- v82_label_rule)
    chk=dict(checked=0, agree=0, disagree=[], ambiguous=0)
    succ=0; fail=0; af3=0
    MISSING={"","-","NA","na","nan","None"}
    blanks=collections.Counter()
    for x in rows:
        dq,ir,lab = x["DockQ_score"].strip(), x["iRMSD_score"].strip(), x["output"]
        if dq in MISSING or ir in MISSING:   # experimental rows carry no quality metrics
            blanks[(dq or "<empty>")]+=1
            continue
        dq=float(dq); ir=float(ir); lab=int(lab); af3+=1
        if dq>0.49 and ir<2.0:   exp=1; succ+=1
        elif dq<=0.40 and ir>=2.0: exp=0; fail+=1
        else: chk["ambiguous"]+=1; continue
        chk["checked"]+=1
        if exp==lab: chk["agree"]+=1
        else: chk["disagree"].append(x["pdb_id"])
    out[m]=dict(rows=len(rows), sources=dict(src),
                positives=sum(1 for x in rows if x["output"]=="1"),
                negatives=sum(1 for x in rows if x["output"]=="0"),
                labelled_af3=af3, label_rule=chk, missing_metric_markers=dict(blanks),
                pct_success=round(100*succ/af3,2) if af3 else None,
                pct_dockq_le_040=round(100*sum(1 for x in rows
                    if x["DockQ_score"].strip() not in MISSING
                    and float(x["DockQ_score"])<=0.40)/af3,2) if af3 else None,
                cols=len(rows[0]))
    print(m, out[m]["rows"], "rows |", out[m]["sources"], "| label agree",
          chk["agree"], "/", chk["checked"], "| disagreements", len(chk["disagree"]))
save("v01_matrix_counts.json", out)
