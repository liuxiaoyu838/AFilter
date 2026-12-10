# Structures

The 4,231 hydrogen-rebuilt complexes that every structural stage reads are **not in this
repository**: they are 2.50 GB unpacked. They are deposited as a separate record, indexed here in
[`structures/MANIFEST.csv`](../structures/MANIFEST.csv), which lists for each file its modality,
name, size and SHA-256.

| | |
|---|---|
| archive | `AFilter_structures_v1.0.0.zip` |
| size | 0.55 GB packed, 2.50 GB unpacked |
| contents | `vhh_checked/` (1,509 files), `vhvl_checked/` (2,722), `MANIFEST.csv`, `README.md` |
| SHA-256 | `3abe34f34f7890e12a6b16ccee3fd8a4dfb9605c3f355a7054e43916edaece40` |

Every file was verified against `MANIFEST.csv` on the way into the archive and read back out of
it afterwards; both passes reported 0 problems.

Restore them next to the pipeline like this:

```bash
unzip AFilter_structures_v1.0.0.zip
mv AFilter_structures_v1.0.0/vhh_checked  structures/
mv AFilter_structures_v1.0.0/vhvl_checked structures/

python - <<'PY'
import csv, hashlib, os
bad = []
for r in csv.DictReader(open("structures/MANIFEST.csv")):
    p = os.path.join("structures", r["modality"] + "_checked", r["file"])
    if not os.path.exists(p):
        bad.append(("missing", p)); continue
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    if h.hexdigest() != r["sha256"]: bad.append(("checksum", p))
print("%d problems" % len(bad))
for k, p in bad[:20]: print(" ", k, p)
PY
```

1,509 are nanobody-antigen and 2,722 antibody-antigen. They are the output of stage S2: hydrogens
rebuilt by PyRosetta and residues renumbered sequentially across the complex. Stripping their
hydrogens and rebuilding them returns them unchanged; see `verification/VERIFICATION.md`.

A note on paths: PyRosetta will not open a file whose path contains a space. If your checkout
sits under such a path, symlink the structures into one that does not.
