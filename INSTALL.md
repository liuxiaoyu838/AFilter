# Installing

Two tiers. The first needs nothing licensed and reproduces every number in the tables. The second
re-runs the structural stages and needs PyRosetta, PyMOL and DockQ.

## 1. Tables only

```bash
conda env create -f environment.yml
conda activate afilter
export AFILTER_ROOT="$PWD"
python tools/verify_release.py
```

That checksums every shipped file against `MANIFEST.csv` and then re-derives the headline numbers
from `data/`. It takes about a minute and should end with `all checks passed`.

The scripts under `verification/scripts/` read a second variable, `AFILTER_VERIFY_ROOT`, which
points at the directory holding the authors' extracted archives rather than at this repository;
see [`verification/REPRODUCTION.md`](verification/REPRODUCTION.md).

### Why the pins

* **scikit-learn 1.0.2.** The archived model objects in `models/` were pickled with it. Under
  1.9+ loading them raises a tree-node dtype error. The pin forces **numpy<2** and **Python 3.9**.
* Nothing else is pinned; the verification scripts use only long-stable interfaces.

The deposit was verified on macOS 15.1 (arm64) with Python 3.9.23, numpy 1.26.4,
scikit-learn 1.0.2, pandas 2.3.1, scipy 1.13.1.

## 2. The structural stages

### PyRosetta - stages S1, S2, S5

Licensed; free for academic use. Get a licence from the Gray Lab at Johns Hopkins University,
then install the **Python 3.9** wheel for your platform. This deposit was verified with
`pyrosetta-2026.48+release.d8de4b42f1-cp39-cp39-macosx_12_0_arm64`.

```bash
pip install /path/to/pyrosetta-<version>-cp39-cp39-<platform>.whl
python -c "import pyrosetta; pyrosetta.init('-mute all'); print('ok')"
```

The wheel is about 1.5 GB. If the download is interrupted, verify it before installing:
`python -c "import zipfile; print(zipfile.ZipFile('<wheel>').testzip() or 'OK')"`.

**PyRosetta cannot open a path that contains a space.** Symlink the structures somewhere clean:

```bash
mkdir -p work/struct/vhh && ln -s "$PWD"/structures/vhh_checked/*.pdb work/struct/vhh/
```

### PyMOL - stage S1

`pymol-open-source` from conda-forge works, but it does not co-install cleanly with the
scikit-learn 1.0.2 pin. Put it in its own environment:

```bash
conda create -n afilter-pymol -c conda-forge python=3.11 pymol-open-source
```

### DockQ - stage S4

```bash
pip install DockQ
```

Only needed to recompute the raw per-chain-pair scores. The archived per-pair JSON is enough to
re-derive the aggregated tables; see `pipeline/s4_dockq_rmsd/dockq_aggregate.py`.

## 3. Structures

`structures/MANIFEST.csv` indexes the 4,231 coordinate files, which are deposited separately as
`AFilter_structures_v1.0.0.zip`, 0.55 GB packed and 2.50 GB unpacked. See
[`docs/structures.md`](docs/structures.md).

## 4. Docker

`Dockerfile` builds the tables-only tier. It is **untested** - it is offered as a starting point,
not as a verified environment. PyRosetta cannot be baked in: it is licensed and not
redistributable.
