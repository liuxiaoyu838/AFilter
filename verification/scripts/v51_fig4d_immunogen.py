"""Figure 4D: do the modelled antigen chains match the immunogens the panel states?

The panel annotates each NeuroMab clone with the immunogen sequence and residue range from the
catalogue. Chain C of the AF3 model is what was actually docked. This checks the two agree.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
from paths import Z2, save

THREE = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
         "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
         "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
STATED = {
  "k13_31r": dict(conf="fold_k13_31r_2_model_3", first=13, last=37, target="rat Kv1.4 P15385",
                  seq="NSHMPYGYAAQARARERERLAHSR"),
  "k65_351": dict(conf="fold_k65_351_3_model_2", first=1308, last=1381, target="rat Caspr P97846",
                  seq="QNHRYKGSYHTNEPKATHDSHPGGKAPLPPSGPAQAPAPTPAPTQVPTPAPAPASGPGPRDQNLPQILEESRSE"),
  "k89_34r": dict(conf="fold_k89_34r_1_model_1", first=837, last=853, target="rat Kv2.1 P15387",
                  seq="HMLPGGGAHGSTRDQSI"),
}

out = {}
for clone, d in STATED.items():
    res = {}
    for ln in open(os.path.join(Z2, "input_neuromab", d["conf"] + ".pdb")):
        if ln.startswith("ATOM") and ln[21] == "C":
            res[int(ln[22:26])] = THREE.get(ln[17:20].strip(), "X")
    modelled = "".join(res[i] for i in sorted(res))
    span = d["last"] - d["first"] + 1
    out[clone] = dict(conformation=d["conf"], target=d["target"],
                      stated_range="%d-%d" % (d["first"], d["last"]),
                      residues_implied_by_range=span,
                      stated_sequence_length=len(d["seq"]),
                      modelled_chain_C_length=len(modelled),
                      sequence_matches=modelled == d["seq"],
                      range_matches_sequence=span == len(d["seq"]))
    print("%-9s modelled==stated %-5s | range %s implies %d residues, sequence has %d %s"
          % (clone, out[clone]["sequence_matches"], out[clone]["stated_range"], span,
             len(d["seq"]), "OK" if span == len(d["seq"]) else "<-- MISMATCH"))

save("v51_fig4d_immunogen.json", out)
