"""Which labelling rule did the pipeline actually apply?

The Methods sentence reads

    correct   = DockQ > 0.49 and iRMSD < 2.0 A
    incorrect = DockQ <= 0.40 OR  iRMSD >= 2.0 A
    everything else excluded

but OR on the incorrect side does not reproduce the modelling matrices. AND does, exactly:
membership of the matrices is set-equal to the AND rule's kept set, for both modalities.
Under OR, 30 nanobody and 95 antibody predictions in which the two measures disagree would
be negatives, and the matrices would hold 1,156 and 1,823 AF3 rows instead of 1,126 and 1,728.

So the rule as implemented is: a prediction is labelled only when DockQ and iRMSD agree.
Everything else -- the two measures disagreeing, or DockQ sitting in the 0.40-0.49 gap --
is excluded. That is 44 nanobody and 102 antibody predictions, 146 in all.
"""
import sys, os, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import MATRIX, save

HERE = os.path.dirname(os.path.abspath(__file__))
DEP  = os.path.abspath(os.path.join(HERE, "..", ".."))

def AND(d, r):
    if d > 0.49 and r <  2.0: return "correct"
    if d <= 0.40 and r >= 2.0: return "incorrect"
    return "excluded"
def OR(d, r):
    if d > 0.49 and r <  2.0: return "correct"
    if d <= 0.40 or  r >= 2.0: return "incorrect"
    return "excluded"

out = {}
for mod in ("vhh", "vhvl"):
    sc = {}
    with open(os.path.join(DEP, "data", "dockq_rmsd", "%s_dockq_score.csv" % mod)) as fh:
        for line in fh:
            line = line.strip()
            if not line: continue
            p = line.split(";"); kv = dict(zip(p[1::2], p[2::2]))
            sc[p[0].replace(".json", "")] = (float(kv["DockQ"]), float(kv["iRMSD"]))

    m = MATRIX[mod]
    if not os.path.exists(m):
        m = os.path.join(DEP, "data", "modelling_matrices",
                         "no_relax_%s_interface_energies_5.csv" % mod)
    rows = list(csv.DictReader(open(m)))
    af3  = {r["pdb_id"] for r in rows if "_AlphaFold3_" in r["pdb_id"]}

    res = {"predictions": len(sc), "matrix_rows": len(rows), "matrix_af3_rows": len(af3)}
    for name, fn in (("AND", AND), ("OR", OR)):
        keep = {n for n, (d, r) in sc.items() if fn(d, r) != "excluded"}
        c = collections.Counter(fn(d, r) for d, r in sc.values())
        res[name] = {"correct": c["correct"], "incorrect": c["incorrect"],
                     "excluded": c["excluded"], "kept": len(keep),
                     "reproduces_matrix": keep == af3}
    # the experimental rows the matrix also holds
    res["sabdab_rows"]  = sum(1 for r in rows if "_SAbDab_" in r["pdb_id"])
    res["heldout_rows"] = sum(1 for r in rows if "_rcsb_" in r["pdb_id"])
    out[mod] = res
    print("%-5s predictions %4d | matrix %4d = %3d SAbDab + %3d held-out + %4d AF3"
          % (mod, res["predictions"], res["matrix_rows"], res["sabdab_rows"],
             res["heldout_rows"], res["matrix_af3_rows"]))
    for name in ("AND", "OR"):
        r = res[name]
        print("      %-3s correct %4d  incorrect %4d  excluded %3d  -> reproduces matrix: %s"
              % (name, r["correct"], r["incorrect"], r["excluded"], r["reproduces_matrix"]))

out["total_excluded"] = out["vhh"]["AND"]["excluded"] + out["vhvl"]["AND"]["excluded"]
out["rule_as_implemented"] = ("correct = DockQ > 0.49 and iRMSD < 2.0 A; "
                              "incorrect = DockQ <= 0.40 and iRMSD >= 2.0 A; "
                              "everything else excluded")
print("\ntotal excluded: %d   rule: %s" % (out["total_excluded"], out["rule_as_implemented"]))
save("v82_label_rule.json", out)
