"""Figure 1B: trace every box of the curation funnel to an archived table."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, collections
from paths import RAW, PREV, save

TARGETS=[9780,3246,1459,1257,1271,1231]
def count_entries(p):
    try:
        with open(p, newline="", errors="replace") as fh:
            rows=[r for r in csv.reader(fh) if r and any(x.strip() for x in r)]
        return len(rows), len({r[0].strip() for r in rows[1:]} if len(rows)>1 else set())
    except Exception:
        return None, None

index=[]
for r,_,fs in os.walk(RAW):
    if "__MACOSX" in r: continue
    for f in fs:
        if not f.lower().endswith((".csv",".tsv",".txt")): continue
        p=os.path.join(r,f)
        try:
            if os.path.getsize(p)>60_000_000: continue
            n=sum(1 for _ in open(p, errors="replace"))
        except Exception: continue
        index.append((n, os.path.relpath(p,RAW)))
by_lines=collections.defaultdict(list)
for n,p in index: by_lines[n].append(p)

out={"files_indexed":len(index), "boxes":{}}
for t in TARGETS:
    exact=by_lines.get(t,[])[:6]
    near=[(n,p) for n,p in index if abs(n-t)<=1 and n!=t][:6]
    out["boxes"][t]=dict(files_with_exactly_this_many_lines=exact,
                         files_within_one_line=[f"{n}: {p}" for n,p in near])
    print(f"{t}: exact line-count matches = {len(by_lines.get(t,[]))}"
          + (f"  e.g. {exact[0]}" if exact else "   <- NO FILE")
          + (f" | within 1: {len(near)}" if near else ""))
save("v19_funnel.json", out)
