"""Aggregate DockQ's per-chain-pair output into one score per prediction.

Why this file exists
--------------------
The archived nanobody script `vhh-json.py` computes

    DockQ_avg_score = sum(DockQ[k] for k in best_result if 'A' in k) / len(best_result)

The numerator runs over chain pairs whose *key* contains the letter `A`; the denominator counts
*all* pairs. For the 1,125 single-interface nanobody complexes that is the identity. For the 45
multi-interface ones it mixes in pairs that do not span the antibody-antigen interface and
divides by an inconsistent count - for example `9hml` has pairs `AC` = 0.032 and `BC` = 0.566 and
is recorded as 0.016, the antibody-antigen value halved.

The archived antibody script does not reproduce the shipped antibody table at all (0 of 1,830
predictions), so a later version was used and is not in the archive. Testing candidate rules
against all 1,830 archived values recovers it: the score is the **unweighted mean over the chain
pairs that span the antibody-antigen interface**. That reproduces the antibody table exactly on
all four metrics (DockQ, F1, iRMSD, LRMSD), worst difference 1.4e-14, and reproduces the nanobody
table for the 1,125 single-interface complexes.

Correcting the nanobody aggregation changes at most 12 labels, all at the edge of the excluded
ambiguous band, so no downstream result moves.

Usage
-----
    from dockq_aggregate import aggregate
    scores = aggregate("path/to/<id>.json", "path/to/<id>.pdb")
    # -> {"DockQ": .., "F1": .., "iRMSD": .., "LRMSD": .., "pairs": ["AB", ...]}

The PDB file is needed only to decide which chains are antibody and which antigen; that comes
from `chain_roles.assign`, which reads the residue ranges in the file name.
"""
import json, os, sys, statistics

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "s5_interface_energy"))
from chain_roles import assign

METRICS = ("DockQ", "F1", "iRMSD", "LRMSD")


def interface_pairs(best_result, antibody_chains, antigen_chains):
    """The keys of `best_result` whose two chains span the antibody-antigen interface."""
    ab, ag = set(antibody_chains), set(antigen_chains)
    out = []
    for key, v in best_result.items():
        c1, c2 = v.get("chain1"), v.get("chain2")
        if c1 is None or c2 is None:          # older DockQ output: fall back to the key
            if len(key) == 2: c1, c2 = key[0], key[1]
            else: continue
        if (c1 in ab and c2 in ag) or (c1 in ag and c2 in ab):
            out.append(key)
    return out


def aggregate(dockq_json, pdb_path):
    with open(dockq_json) as fh:
        d = json.load(fh)
    res = d.get("best_result") or {}
    if not res:
        raise ValueError("no best_result in %s" % dockq_json)
    ab, ag, _how = assign(pdb_path)
    keys = interface_pairs(res, ab, ag)
    if not keys:
        raise ValueError("no antibody-antigen chain pair in %s" % dockq_json)
    out = {m: statistics.mean(res[k][m] for k in keys) for m in METRICS}
    out["pairs"] = sorted(keys)
    return out


def archived_nanobody_rule(dockq_json):
    """The rule the archived vhh-json.py actually applies. Kept for traceability."""
    with open(dockq_json) as fh:
        res = (json.load(fh).get("best_result") or {})
    n = len(res)
    return {m: sum(v[m] for k, v in res.items() if "A" in k) / n for m in METRICS}


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__); sys.exit(2)
    print(json.dumps(aggregate(sys.argv[1], sys.argv[2]), indent=1))
