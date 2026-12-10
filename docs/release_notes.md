# Release notes — v1.0.0

## Provenance

Assembled from the two working-directory archives supplied by the authors:

| archive | contents | role |
|---|---|---|
| `AFilter_final_code&data_1.zip` | 11,087 files, 3.43 GB expanded | the analysis tree: `last version/` (final scripts, tables, models) and `second-to-last version/` (curation, DockQ JSON, earlier split variants) |
| `AFilter_final_code&data_2.zip` | 8,406 files, 4.62 GB expanded | figure sources, the external test set, the NeuroMab application, AF3 outputs, and a separate follow-up study |
| `no_relax_pdb.zip` | 12,510 files, 10.2 GB expanded | supplied after the first verification pass: an **AF3Score** re-scoring of the 706 validation structures, which makes the ipTM baseline reproducible |

19,493 files and 8.05 GB in total. Both archives pass a full CRC check. One file could not be
extracted on macOS — a 1,175-byte Windows shortcut whose name is not valid UTF-8
(`second-to-last version/8_data_analysis/2/2 - <mojibake>.lnk`); it is a shortcut, not data.

## What was done to the files

* The pipeline directories were renamed `s0_curation` … `s8_validation`. The scripts inside keep
  their original relative paths, which they encode internally.
* **Two edits, applied mechanically.** First, the hard-coded prefixes
  `/home/lxy/AF3-opti-{447,477,14,12,18}` were replaced by a `ROOT` resolved at run time from
  `$AFILTER_ROOT` or by walking up from the script — 130 substitutions across 62 of the shipped
  scripts. Second, `recl_seq_vhh.py` and `recl_seq_vhvl.py` carried `import torch`, `import dgl`
  and `import networkx as nx`, none of which either script uses; left in place they would make a
  curation step depend on a deep-learning stack for nothing, so the three lines are commented out
  with the reason on the line. Every shipped script compiles.
* 20 byte-identical duplicate scripts were dropped.
* Data was reorganised under `data/` by kind rather than by working directory.
* Two files were **added**: `pipeline/s5_interface_energy/chain_roles.py`, which recovers the
  chain assignments the archive lost, and `pipeline/s4_dockq_rmsd/dockq_aggregate.py`, which is
  the antibody DockQ aggregation rule, recovered by testing candidates against all 1,830 archived
  values.
* `tools/verify_release.py` and the whole of `verification/` were added.
* From the third archive, the 706 `summary_confidences.json` records were consolidated into
  `data/af3_confidence/{vhh,vhvl}_summary_confidences.jsonl` (lossless, one record per line) and
  a tidy `iptm_{vhh,vhvl}.csv` joining them to label, provenance, DockQ and AFilter score.

Nothing was invented, back-filled or silently patched. Where the archive is incomplete, the gap
is named.

## Contents

| item | count |
|---|---|
| pipeline scripts | 87 |
| tabular files | 347 |
| trained model objects | 15 `.pkl` |
| figure-panel source tables | 183 of the 222 in the archive (the rest belong to the separate study) |
| PDB structures (manifest only) | 4,231 |
| verification scripts | 56, with 47 recorded results |
| **total files shipped** | **585, 82 MB** (structures excluded) |

## Scope: what belongs to this manuscript

This deposit carries the data and code for the analyses the manuscript describes, and nothing
else. Work done while checking the paper that did not reach it was removed before upload:

| removed | why |
|---|---|
| `v45`, `v48`, `v49`, `v50` | redraws of Figures 3C, 2A and 4 that the manuscript does not use |
| `v52_upside` | planning for the audit, not a result |
| `v64_pertarget`, `v66_seeds` | per-target and seed-depth analyses the paper does not report |
| `v74_mechanism_figures` and `figures/mechanism/` | seven figures belonging to a separate report |
| `v75`-`v79` | model-design sweeps over architectures, feature sets and aggregations; the paper reports one design |
| `v80_iptm_as_reward`, `v81_seed_spread` | analyses added by that report |
| `MODELDESIGN.md`, `NOVELTY.md` | the design sweep and a literature check, neither of them a computation in the paper |
| `REPORT_AFilter_vs_ipTM_2026-12-09.pdf` and `reports/` | that report and its build chain |

What stays reproduces the manuscript: the nine pipeline stages, every tabular result behind a
figure or a table, the trained models, and the verification scripts that re-derive the reported
numbers.

### Scope: what belongs to this manuscript

The second archive also holds a substantial body of work for a **separate follow-up study**
(AFilter 2.0: "ML-Optimized Interface Energy Analysing and DL-Optimized MMPBSA Filtering"). None
of it is referenced by this manuscript and all of it is excluded:

| excluded | why |
|---|---|
| `20_MD/`, `pulling/`, `Valid MD/` | GROMACS molecular dynamics and steered-MD pulling. The manuscript mentions molecular dynamics zero times. |
| `MLP - calcu/`, `MLP_predict/` | a three-layer perceptron predicting experimental binding free energy from MM-PBSA, SASA and water-bridge counts. "MLP", "MMPBSA" and "water bridge" appear zero times. |
| `SASA/` | solvent-accessible surface area tables for that study. |
| `CD163 Abs preliminary prediction/` | a different antigen; "CD163" appears zero times. |
| `front/` | RFdiffusion-designed CXCR2 binders, a third project. |

Two files under `20_MD/` are exceptions and **are** shipped: `best_{vhh,vhvl}_RF_model_log.csv`
and the deployed model pickles, which are the S8 selection output and belong to this study despite
their location.

The shape-complementarity, packstat and dG tables in `data/interface_energies/*_score.csv` are in
scope — they cover the 4,231 structures of this study — but no figure in this version uses them.

## Known gaps in the archived material

Properties of the archives, documented rather than patched:

1. **The generation runs' own AF3 confidence output is absent.** ipTM survives in exactly 18 of
   the archived files, all for three Figure 1 demonstration complexes. The Figure 3E baseline is
   nevertheless reproducible, and reproduces exactly, from the AF3Score re-scoring in the third
   archive — but a re-scoring of final coordinates is not the same thing as the confidence AF3
   emitted while generating them. See `verification/IPTM.md`.
2. **No plotting code.** Every panel was drawn in GraphPad Prism. The 222 panel source tables are
   parsed and the in-scope 183 are shipped in `data/figure_source/`.
3. **The 95 %-identity clustering step is absent.** Only its output is archived. The script named
   `seq_similar.py` does not compute identity; it reorders chains.
4. **`Ab_chain.txt` / `Ag_chain.txt` are absent.** The `old_chain_id/` tree that `label_chain_id.py`
   copied them from survives as **empty directories**. `chain_roles.py` recovers the same roles
   from the file names; validated on all 4,231 structures.
5. **The antibody-side DockQ aggregation script is absent.** The archived `vhvl-json.py`
   reproduces 0 of 1,830 values. The rule was recovered and is shipped.
6. **~1,000 per-replicate training directories were not kept.** Only the selected runs retain
   their `.pkl`. All 182,500 evaluation records are complete.
7. **`pt.py` has no seed on the validation-balancing step**, so the exact membership of the
   validation sets cannot be regenerated. The shipped split files are the ones that were used.
8. **Four PDB identifiers were corrupted** into scientific notation by a spreadsheet round trip,
   which is why the S0 reproduction recovers 1,469 of 1,473 entries rather than all of them.
9. **Figure 1B's "1,257" box has no source.** No archived table has 1,250–1,262 rows or lines.

## Verification

`verification/` holds an independent end-to-end re-derivation; see
[`verification/VERIFICATION.md`](../verification/VERIFICATION.md). Of the claims checked,
36 are verified, 10 need a minor numerical correction, 23 are contradicted by the archived data,
and 3 cannot be checked because the source file is absent.

[`verification/CONFOUND.md`](../verification/CONFOUND.md) measures the methodological issue that
changes how the headline numbers should be read, and
[`verification/IPTM.md`](../verification/IPTM.md) recomputes the ipTM comparison in full.

## Upgrade path

1. Run S1–S5 on the new complexes into a fresh directory; do not mix with `*_checked/`.
2. Extend the matrices in S6, keeping `pdb_id` as the join key.
3. Retrain with S7 and re-select with S8, reporting the seed distribution rather than the maximum,
   and splitting by PDB entry rather than by conformation. Point `RandomForest.py` at
   `*_train_set.csv` rather than at the undivided pool, which is what puts all 706 validation
   conformations into training today.
4. Consider ipTM as a 37th feature: it is complementary to the energy terms, worth about
   +0.013 AUC under PDB-grouped splits (`verification/IPTM.md`).
5. Bump the version in `CITATION.cff`, `.zenodo.json` and this file, and mint a new DOI.

## File manifest

`MANIFEST.csv` lists every shipped file with its size and SHA-256. Verify a checkout with:

```bash
python tools/verify_release.py          # checksums plus the headline numbers
python tools/verify_release.py --quick  # skip the checksum pass
```
