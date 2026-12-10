"""Extract every Prism figure table in the archive to CSV, with an inventory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, json, re
from paths import RAW, RES, save
import pzfx

OUT=os.path.join(RES,"figure_source"); os.makedirs(OUT, exist_ok=True)
files=[]
for r,_,fs in os.walk(RAW):
    if "__MACOSX" in r: continue
    for f in fs:
        if f.lower().endswith(".pzfx") and not f.startswith("._"):
            files.append(os.path.join(r,f))
files.sort()
inv=[]; ntab=0; bad=[]; used=set()
for p in files:
    try: tabs=pzfx.read(p)
    except Exception as e: bad.append((p,str(e))); continue
    stem=re.sub(r"[^A-Za-z0-9]+","_",os.path.splitext(os.path.basename(p))[0]).strip("_")
    for i,t in enumerate(tabs):
        ntab+=1
        tt=re.sub(r"[^A-Za-z0-9]+","_",t["title"] or f"table{i}").strip("_")[:60]
        name=f"{stem}__{tt or i}.csv"
        if name in used:
            k=2
            while f"{stem}__{tt or i}_{k}.csv" in used: k+=1
            name=f"{stem}__{tt or i}_{k}.csv"
        used.add(name)
        path=os.path.join(OUT,name)
        n=max((len(v) for _,v in t["columns"]), default=0)
        with open(path,"w",newline="") as fh:
            w=csv.writer(fh); w.writerow([c for c,_ in t["columns"]])
            for k in range(n):
                w.writerow([(v[k] if k<len(v) else "") for _,v in t["columns"]])
        inv.append(dict(csv=name, source=os.path.relpath(p,RAW), table_title=t["title"],
                        columns=[dict(name=c, rows=len(v)) for c,v in t["columns"]]))
print("pzfx files:",len(files),"| tables:",ntab,"| unreadable:",len(bad))
json.dump(inv, open(os.path.join(OUT,"_inventory.json"),"w"), indent=1)
save("v30_pzfx.json", dict(pzfx_files=len(files), tables=ntab, unreadable=bad))
