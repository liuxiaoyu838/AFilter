"""Figure 2D: interface interaction counts for the four representative complexes."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, re, collections
from paths import Z2, save

D=os.path.join(Z2,"2F")
LABEL={"7unz":"False case 1","7voa":"False case 2","7a4y":"True case 1","8s0l":"True case 2"}
PUB={"7unz":dict(contacts=28,hbond=3,salt=0,pi=0),
     "7voa":dict(contacts=75,hbond=10,salt=0,pi=0),
     "7a4y":dict(contacts=46,hbond=12,salt=1,pi=0),
     "8s0l":dict(contacts=86,hbond=16,salt=3,pi=0)}
out={}
for fn in sorted(os.listdir(D)):
    if not fn.endswith(".csv"): continue
    pdb=re.search(r"relax_([0-9a-z]{4})_",fn).group(1)
    with open(os.path.join(D,fn)) as fh:
        rows=[r for r in csv.DictReader(fh)]
    hdr=list(rows[0]) if rows else []
    def col(frag):
        for h in hdr:
            if frag.lower() in (h or "").lower().replace("\n"," "): return h
        return None
    c_hb=col("# H-Bond"); c_si=col("Specific Interactions")
    contacts=len(rows)
    hb_sum=0
    for r in rows:
        v=(r.get(c_hb) or "").strip()
        if v:
            try: hb_sum+=int(float(v))
            except ValueError: pass
    # second, independent reading: count hydrogen bonds named in the free-text column
    hb_txt=0; salt=0; pi=0
    for r in rows:
        t=(r.get(c_si) or "")
        hb_txt+=len(re.findall(r"[Hh]ydrogen\s*[Bb]ond|H-?Bond", t))
        salt  +=len(re.findall(r"[Ss]alt\s*[Bb]ridge", t))
        pi    +=len(re.findall(r"[Pp]i-?[Ss]tack|π", t))
    rows_with_hb=sum(1 for r in rows if (r.get(c_hb) or "").strip() not in ("","0"))
    out[pdb]=dict(label=LABEL[pdb], file=fn, relaxed=("relax_" in fn),
                  contact_rows=contacts, hbond_sum_of_column=hb_sum,
                  hbond_from_text=hb_txt, rows_containing_a_hbond=rows_with_hb,
                  salt_bridges_from_text=salt, pi_from_text=pi, published=PUB[pdb])
    print(f"{pdb} {LABEL[pdb]:14s} contacts={contacts:3d} (pub {PUB[pdb]['contacts']:3d})  "
          f"H-bond sum={hb_sum:3d} text={hb_txt:3d} rows={rows_with_hb:3d} (pub {PUB[pdb]['hbond']:3d})  "
          f"salt={salt} (pub {PUB[pdb]['salt']})")
save("v21_fig2d.json", out)
