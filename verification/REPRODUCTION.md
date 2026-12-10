# How the verification was run

Everything in `VERIFICATION.md` comes from the scripts in `verification/scripts/`, run against the
three archives the authors supplied — the two working directories, plus `no_relax_pdb.zip` (the
AF3Score re-scoring run that `IPTM.md` uses). Every stage was run at **full scale**, not on
a sample. The raw outputs are in `verification/results/` as JSON.

## Environment

| | |
|---|---|
| platform | macOS 15.1, arm64 |
| Python | 3.9 (conda-forge) |
| scikit-learn | 1.0.2 (pinned: the archived pickles do not load under 1.9+) |
| numpy / pandas / scipy | 1.26.4 / 2.3.1 / 1.13.1 |
| PyRosetta | 2026.48+release.d8de4b42f1, cp39, macosx_12_0_arm64 |
| PyMOL | conda-forge `pymol-open-source`, in its own environment |
| pdb2sql | from PyPI |

Scripts are run with `python -I` from `verification/scripts/`, which is also where `paths.py`
resolves the archive locations. Set `AFILTER_VERIFY_ROOT` to the directory holding the extracted
archives (it defaults to `~/AFilter`); the layout beneath it is `_raw/zip1`, `_raw/zip2`,
`_verify/results`, `_verify/work`. The scripts read the extracted archives; they never write into
them.

## Order

```bash
cd verification/scripts
P=<python 3.9 with scikit-learn 1.0.2>

# tables only - no licensed software
$P -I v01_matrix_counts.py      # matrix composition and the label rule
$P -I v02_fig1c.py              # Figure 1C on the benchmark set the text describes
$P -I v05_importance.py         # Figure 2B, 500 archived runs
$P -I v07_fig1de.py             # Figures 1D and 1E
$P -I v08_fig2e.py              # Figure 2E distributions and single-feature AUCs
$P -I v09_matrix_rebuild.py     # S6: rebuild both matrices from the per-term tables
$P -I v10_splits.py             # split sizes, overlap, composition
$P -I v12_s8_valid.py           # re-score the selected models
$P -I v13_modellogs.py          # the 182,500-evaluation sweep
$P -I v14_fig3c.py              # Figure 3C and the RF-vs-GBDT significance claim
$P -I v15_dockq_aggregate.py    # S4: recover the DockQ aggregation rule
$P -I v16_fig4.py               # Figures 4B, 4C, 4D
$P -I v19_funnel.py             # trace every Figure 1B box to a file
$P -I v20_chain_roles.py        # chain assignment on all 4,231 structures
$P -I v21_fig2d.py              # Figure 2D interaction counts
$P -I v25_s7_train.py           # S7 bit-exactness for the three selected seeds
$P -I v26_curation.py           # S0: reproduce the curation cascade
$P -I v28_abstract_claims.py    # the two quantitative claims in the Abstract
$P -I v30_dump_pzfx.py          # extract all 222 Prism figure tables
$P -I v33_iptm.py               # exhaustive search for AF3 confidence output
$P -I v36_relax.py              # the archived relax / no-relax comparison
$P -I v43_confound.py           # the experimental-structure confound (slow: ~30 min)
$P -I v44_iptm.py               # the ipTM baseline, from no_relax_pdb.zip (see IPTM.md)

# needs PyMOL
<pymol python> -I s1_strip_h.py  {vhh|vhvl} <shard> <nshard>

# needs PyRosetta
$P -I s2_rebuild_h.py {vhh|vhvl} <shard> <nshard>    # S1+S2 round trip
$P -I s5_energy.py    {vhh|vhvl} <shard> <nshard>    # S5, all 4,231 structures
$P -I v37_s5_compare.py                              # S5 against the archived tables
$P -I v38_fig2c.py                                   # the three Figure 2C annotations
$P -I v39_overhead.py                                # timings
```

`s1_strip_h.py`, `s2_rebuild_h.py` and `s5_energy.py` take a shard index and a shard count so they
can be run in parallel; the comparison scripts merge the shards.

## The third archive

`no_relax_pdb.zip` is 3.98 GB and 12,510 entries; only a small part of it is needed. Extract that
part and point `v44_iptm.py` at it:

```bash
mkdir -p nrp && cd nrp
unzip -q /path/to/no_relax_pdb.zip \
  'no_relax_pdb/vhh.csv' 'no_relax_pdb/vhvl.csv' \
  'no_relax_pdb/vhh/*.pdb' 'no_relax_pdb/vhvl/*.pdb' \
  'no_relax_pdb/vhh_output/af3score_outputs/*' \
  'no_relax_pdb/vhvl_output/af3score_outputs/*' \
  -x '*/confidences.json'          # 706 PAE matrices, 7 GB, not needed
cd ..
NRP=$PWD/nrp/no_relax_pdb \
ARCH='<...>/original final code/last version' \
OUTDIR=$PWD/../results $P -I v44_iptm.py
```

That leaves 400 MB and 706 + 706 files, and was checked to give a `v44_iptm.json` identical to the
one shipped in `results/`.

`v44_iptm.py` reads `NRP`, `ARCH` (the `last version` working directory) and `OUTDIR` from the
environment, and needs `chain_roles.py`, which is alongside it and also shipped as
`pipeline/s5_interface_energy/chain_roles.py`.

## Two practical notes

* **PyRosetta cannot open a path containing a space.** The archives extract to
  `original final code/...`, so the structures are symlinked into a space-free working directory
  first. `paths.py` has `WORK` for this.
* **The scripts are kept apart from the data.** Extracted archives are untrusted input; the
  verification scripts live in their own directory and are run with `-I` so nothing is imported
  from alongside the data.

## What each script needs beyond this deposit

18 of the 52 verification scripts run on the deposit alone. The rest read the authors'
extracted archives (`zip1`, `zip2`), the external benchmark download, or licensed software;
each of those exits with a line saying what is missing rather than a traceback.

| script | also needs |
|---|---|
| `s1_strip_h.py` | PyMOL |
| `s2_rebuild_h.py` | PyRosetta |
| `s5_energy.py` | PyRosetta |
| `v01_matrix_counts.py` | **nothing else** |
| `v02_fig1c.py` | zip1 |
| `v05_importance.py` | zip1 |
| `v07_fig1de.py` | **nothing else** |
| `v08_fig2e.py` | **nothing else** |
| `v09_matrix_rebuild.py` | zip1 |
| `v10_splits.py` | zip1 |
| `v12_s8_valid.py` | zip1 |
| `v13_modellogs.py` | **nothing else** |
| `v14_fig3c.py` | **nothing else** |
| `v15_dockq_aggregate.py` | zip1 |
| `v16_fig4.py` | zip2 |
| `v19_funnel.py` | zip1 |
| `v20_chain_roles.py` | **nothing else** |
| `v21_fig2d.py` | zip2 |
| `v22_s2_merge.py` | **nothing else** |
| `v25_s7_train.py` | zip1 |
| `v26_curation.py` | zip1 |
| `v28_abstract_claims.py` | **nothing else** |
| `v30_dump_pzfx.py` | **nothing else** |
| `v33_iptm.py` | **nothing else** |
| `v36_relax.py` | zip2 |
| `v37_s5_compare.py` | zip1 |
| `v38_fig2c.py` | PyRosetta |
| `v39_overhead.py` | PyRosetta, zip1 |
| `v43_confound.py` | **nothing else** |
| `v44_iptm.py` | zip1 |
| `v46_knn.py` | **nothing else** |
| `v47_figS1.py` | **nothing else** |
| `v51_fig4d_immunogen.py` | zip2 |
| `v53_headline.py` | **nothing else** |
| `v54_gap.py` | **nothing else** |
| `v55_transfer.py` | **nothing else** |
| `v56_transfer_dockq.py` | DockQ, benchmark |
| `v56_transfer_eval.py` | benchmark |
| `v56_transfer_features.py` | PyRosetta, benchmark |
| `v56_transfer_index.py` | benchmark |
| `v56_transfer_rank.py` | benchmark |
| `v57_discriminate.py` | benchmark |
| `v58_pooled.py` | benchmark |
| `v67_sidechain.py` | zip2 |
| `v68_native_energy.py` | PyRosetta, zip2 |
| `v69_clash_anatomy.py` | PyRosetta, zip2 |
| `v70_clash_vs_hasclash.py` | **nothing else** |
| `v71_rotamer_vs_clash.py` | zip2 |
| `v72_repack_only.py` | PyRosetta, zip2 |
| `v73_relax_controlled.py` | PyRosetta, zip2 |
| `v82_label_rule.py` | **nothing else** |
| `v83_descriptive_groups.py` | zip1 |
