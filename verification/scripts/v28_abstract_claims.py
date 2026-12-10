"""The two quantitative claims in the Abstract, on every split they could refer to."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, json
import numpy as np
from paths import RES, save

v12=json.load(open(os.path.join(RES,"v12_s8_valid.json")))
v16=json.load(open(os.path.join(RES,"v16_fig4.json")))
out={}
for m,label in (("vhh","nanobody-antigen"),("vhvl","antibody-antigen")):
    v=v12[m]
    val=dict(split="archived validation",
             eliminated_pct=round(100*v["TN"]/(v["TN"]+v["FP"]),2),   # of true negatives caught
             retained_pct=v["TPR"])
    e=v16["fig4b_"+m]
    ext=dict(split="independent test (Jun-Nov 2025)",
             eliminated_pct=round(100*e["TN"]/(e["TN"]+e["FP"]),2),
             retained_pct=e["TPR"])
    out[label]=dict(validation=val, external=ext)
    print(f"{label}:")
    print(f"   validation : eliminates {val['eliminated_pct']}% of erroneous, retains {val['retained_pct']}% of true")
    print(f"   external   : eliminates {ext['eliminated_pct']}% of erroneous, retains {ext['retained_pct']}% of true")
out["claim_over_90_eliminated"]=all(
    out[l][s]["eliminated_pct"]>90 for l in out if isinstance(out[l],dict) for s in ("validation","external"))
out["claim_over_90_retained"]={l:{s:out[l][s]["retained_pct"]>90 for s in ("validation","external")}
                               for l in out if isinstance(out[l],dict)}
print("eliminates >90% everywhere:", out["claim_over_90_eliminated"])
print("retains  >90%:", out["claim_over_90_retained"])
save("v28_abstract_claims.json", out)
