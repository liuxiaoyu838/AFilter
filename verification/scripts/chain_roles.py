"""Derive which chains are antibody and which are antigen, from the file name.

Stage S2 renumbers residues sequentially across the whole complex, so the two ranges in
`<pdb>_Abseq<a>-<b>---Agseq<c>-<d>_<source>_<id>.pdb` identify the two blocks directly.

    ab, ag, how = assign("/path/to/7unz_Abseq1-120---Agseq121-430_AlphaFold3_1.pdb")

`how` is "residue_range" when the chains' residue numbers fall inside the two ranges, and
"chain_length" for the files that number residues per chain, where the antibody block is
instead the leading chains in file order that sum to the antibody length.
"""
import os, re, collections

NAME = re.compile(r"Abseq(\d+)-(\d+)---Agseq(\d+)-(\d+)")

def chain_ranges(pdb_path):
    """{chain: (first_resnum, last_resnum, n_residues)} in file order."""
    seen = collections.OrderedDict()
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                c = line[21]
                try: r = int(line[22:26])
                except ValueError: continue
                if c not in seen: seen[c] = [r, r, set()]
                e = seen[c]
                if r < e[0]: e[0] = r
                if r > e[1]: e[1] = r
                e[2].add((r, line[26]))
    return collections.OrderedDict((c, (v[0], v[1], len(v[2]))) for c, v in seen.items())

def assign(pdb_path):
    m = NAME.search(os.path.basename(pdb_path))
    if not m:
        raise ValueError("file name carries no Abseq/Agseq ranges: %s" % pdb_path)
    a0, a1, g0, g1 = (int(x) for x in m.groups())
    ch = chain_ranges(pdb_path)
    ab = [c for c, (lo, hi, _) in ch.items() if lo >= a0 and hi <= a1]
    ag = [c for c, (lo, hi, _) in ch.items() if lo >= g0 and hi <= g1]
    if ab and ag and len(ab) + len(ag) == len(ch):
        return ab, ag, "residue_range"
    # fall back: the leading chains that accumulate to the antibody length
    want = a1 - a0 + 1
    ab, n = [], 0
    for c, (_, _, k) in ch.items():
        if n >= want: break
        ab.append(c); n += k
    ag = [c for c in ch if c not in ab]
    if n == want and ag:
        return ab, ag, "chain_length"
    raise ValueError("cannot assign chains for %s (chains=%s)" % (pdb_path, dict(ch)))
