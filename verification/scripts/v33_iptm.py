"""Does any AlphaFold3 confidence output survive for the benchmark set?"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json, collections, re
from paths import RAW, save

hits=[]; scanned=0; withiptm=[]
for r,_,fs in os.walk(RAW):
    if "__MACOSX" in r: continue
    for f in fs:
        if not f.endswith(".json"): continue
        if "summary_confidences" in f or "confidence" in f.lower():
            p=os.path.join(r,f); hits.append(os.path.relpath(p,RAW))
            try:
                d=json.load(open(p))
            except Exception: continue
            if isinstance(d,dict) and any(k.lower()=="iptm" or "iptm" in k.lower() for k in d):
                withiptm.append(os.path.relpath(p,RAW))
        scanned+=1
# which complexes do they belong to?
cplx=collections.Counter()
for p in withiptm:
    m=re.search(r"fold_([0-9a-z]{4})", p, re.I) or re.search(r"([0-9][a-z0-9]{3})_", os.path.basename(p))
    cplx[m.group(1).lower() if m else os.path.dirname(p)]+=1
out=dict(json_files_scanned=scanned, confidence_files=len(hits),
         files_with_iptm=len(withiptm), complexes=dict(cplx),
         examples=withiptm[:20])
print("json files scanned:", scanned)
print("confidence-named files:", len(hits), "| of those carrying ipTM:", len(withiptm))
print("they belong to:", dict(cplx))
save("v33_iptm.json", out)
