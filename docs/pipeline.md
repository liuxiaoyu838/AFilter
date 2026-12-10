# Pipeline, stage by stage

Nine stages, S0-S8. The directory names under `pipeline/` are new; the scripts inside keep the
relative paths of the original working tree, so run them from the repository root with
`AFILTER_ROOT` set, or leave it unset and let each script walk up to find the root.

```
S0 curation -> S1 strip H -> S2 rebuild H -> S3 completeness -> S4 DockQ/RMSD
                                                                    |
                    S8 validation <- S7 training <- S6 matrices <- S5 energies
```

The only edit made to any archived script is the substitution of the hard-coded prefixes
`/home/lxy/AF3-opti-{447,477,14,12,18}` by a `ROOT` resolved at run time: 130 substitutions
across 62 of the 77 shipped scripts. 20 further scripts were byte-identical duplicates and were
dropped.

---

## S0 - dataset curation

| | |
|---|---|
| scripts | `pipeline/s0_curation/non-redundant.py`, `new_pdb_data/**/*.py`, `ALL_CHECK*.py` |
| inputs | `data/curation/sabdab_summary_all_raw.tsv` - 19,219 rows, 9,780 unique PDB entries |
| outputs | `data/curation/SAbDab_max95_non_redundant.csv`, `new_sabdab.csv`, `rcsb_true_{1,2}.csv` |
| feeds | Figure 1B, Figure 3B |

Filters, in order: antibody sequence identity < 95 %; resolution < 2.8 A; antigen type
protein/peptide; chain-order consistency; missing-residue completeness.

The filter that reproduces `new_sabdab.csv` is:

```
PDB in SAbDab_max95_non_redundant
  AND resolution < 2.8
  AND at least one component of antigen_type is protein or peptide   # mixed antigens are kept
  AND scfv is FALSE
```

That gives **1,469 of the 1,473 archived PDB entries with no false positives**. The four misses
are the entries whose identifiers a spreadsheet round trip destroyed into scientific notation
(`5.00E+94`, `6.00E+56`, `7.00E+53`, `7.00E+72` for 5E94, 6E56, 7E53, 7E72), which cannot be
matched back. Note the "at least one" in the antigen rule: `9cb5` has
`antigen_type = "protein | nucleic-acid"` and the authors keep it.

**Not reproducible:** the 95 %-identity clustering itself. Only its output is archived. The script
named `seq_similar.py` does not compute identity - it reorders chains.

Two temporal windows are kept strictly apart: experimental reference, PDB date on or before
2021-09-30 (the AF3 training cut-off); AF3 benchmark, 2021-10-01 to 2025-05-07; external test,
2025-06 to 2025-11.

## S1 - hydrogen stripping

`pipeline/s1_remove_h/0_remove_H_save_pdb.py` - PyMOL `remove hydrogens`, written to `*_remove/`.
Edit `input_path` / `output_path` at the top; both are relative to the working directory.

`x` is a reserved word in the PyMOL API; do not name an object `x` if you adapt this script.

## S2 - hydrogen rebuild and renumbering

`pipeline/s2_add_h/recl_{vhh,vhvl}.py` - PyRosetta `pose_from_pdb` then `dump_pdb`, which rebuilds
hydrogens with Rosetta's routines and renumbers residues **sequentially across the whole
complex**. Output `*_checked/`, the input of every later stage. That sequential renumbering is
what makes `chain_roles.py` work.

## S3 - completeness checks

`pipeline/s3_completeness/**/miss_res_in_interface_*.py` reject complexes whose interface carries
missing residues. The rejection lists are shipped as `data/curation/completeness_*_log.csv`. They
account exactly for the 9 nanobody and 6 antibody PDB entries that appear in the DockQ tables but
not in the final benchmark sets: 78 -> 69 and 121 -> 115 PDB entries, 1,170 -> 1,035 and
1,830 -> 1,740 conformations.

## S4 - DockQ and RMSD

| script | output | feeds |
|---|---|---|
| `RMSD_{vhh,vhvl}.py` | `data/dockq_rmsd/alphafold3_*_rmsd.csv` | - |
| `{vhh,vhvl}-json.py` | per-prediction DockQ JSON | - |
| `dockq_{vhh,vhvl}.py` | `data/dockq_rmsd/*_dockq_score.csv` | Figure 1C, labels |
| `dockq_aggregate.py` | **added here**: the aggregation rule, recovered | - |

RMSD uses PyMOL `cmd.align(model, native, cycles=1)`.

Labels: positive if DockQ > 0.49 **and** iRMSD < 2.0 A; negative if DockQ <= 0.40 **or**
iRMSD >= 2.0 A; the band between is dropped.

**Known issue in the archived nanobody aggregation.** `vhh-json.py` computes

```python
DockQ_avg_score = sum(DockQ[k] for k in best_result if 'A' in k) / len(best_result)
```

The numerator runs over chain pairs whose name contains `A`; the denominator counts *all* pairs.
For the 1,125 single-interface nanobody complexes this is the identity. For the 45 multi-interface
ones it mixes in non-antibody-antigen interfaces and divides by an inconsistent count. Recomputing
over antibody-antigen pairs only changes at most 12 nanobody labels, all at the edge of the
excluded band.

The antibody table does **not** follow that formula - 0 of 1,830 values match - and instead
matches a clean unweighted mean over antibody-antigen chain pairs, on all four metrics, worst
difference 1.4e-14. The script that produced it is a later version that is not in the archive;
`dockq_aggregate.py` is that rule, written out and tested.

## S5 - interface energy decomposition

`pipeline/s5_interface_energy/complex_{vhh,vhvl}-{Ab,Ag}_interface.py` - for each complex,
interface residues are those with any inter-chain heavy-atom distance < 6 A
(`pdb2sql.interface.get_contact_residues`), and for every such residue 18 REF2015 terms are
written out:

```
fa_elec, fa_dun, hbond_sr_bb, hbond_lr_bb, hbond_bb_sc, hbond_sc, fa_atr, fa_rep, fa_sol,
rama_prepro, p_aa_pp, fa_intra_sol, yhh_planarity, fa_intra_rep, lk_ball_wtd, pro_close,
dslf_fa13, omega
```

Score-function weights are set explicitly (the REF2015 values) rather than via
`get_fa_scorefxn()`, so the numbers do not drift with the default score-function version. The
recorded per-residue values are **unweighted** - they come from `residue_total_energies`.
**No relaxation is applied**, hence the `no_relax` naming.

`complex_{Ab,Ag}_energies_{vhh,vhvl}.py` aggregate to one row per complex with the schema
`pdb_id, <side>_avg, value, <side>_total, value`.

Chain roles come from `Ab_chain.txt` / `Ag_chain.txt`, which `label_chain_id.py` copied from an
`old_chain_id/` tree. That tree survives in the archive as **empty directories**; the files are
gone. Use `chain_roles.py` instead - it derives the same roles from the residue ranges in the file
name and was validated on all 4,231 structures.

`data/interface_energies/{vhh,vhvl}_score.csv` hold shape complementarity, packstat and dG per
complex. They are retained as pipeline output; no figure in this version of the manuscript uses
them.

## S6 - modelling matrices

| script | output | feeds |
|---|---|---|
| `{vhh,vhvl}_re_csv.py` | `data/dockq_rmsd/*_RMSD_DockQ_Energies.csv` | Figures 1C, 2E |
| `{vhh,vhvl}_sabdab_csv.py` | the reference distribution | Figure 2E |
| `{vhh,vhvl}_rcsb_csv.py` | the external test set | Figure 4B |
| `splits_*/pt.py` | stratified 80/20 split, then the validation set balanced to 1:1 | Figure 3B |

Column layout: `pdb_id`, then the five quality metrics, then 36 features, then `output`. **Select
features by name, never by position** - the column order differs between the two files.

**The 36 features are sums over interface contact residues, not per-residue means.** The merge
script takes field 4 of each per-term row, which is `<side>_total`. Verified on all 147,060 cells:
every one equals the total. On the 120,839 cells where the total and the average are not
numerically identical, 100 % match the total.

**`pt.py` has no seed on the balancing step.** `train_test_split` is seeded at 42, but
`balance_classes` calls `x.sample(min_count)` without `random_state`, so the exact membership of
the validation set is not reproducible. The shipped split files are the ones that were used.

## S7 - training and feature importance

`pipeline/s7_training/{vhh,vhvl}_code/files/RandomForest.py`, per replicate:

1. `train_test_split(test_size=0.2, random_state=seed)` - note: **not** stratified at this level;
2. `RandomForestClassifier(n_estimators=100, max_depth=5, random_state=seed)`, feature ranking by
   mean decrease in impurity;
3. top-10 features retained, 5-fold `StratifiedKFold(shuffle=True, random_state=seed)`;
4. decision threshold = the smallest FPR at which TPR still reaches 0.90;
5. artefacts: `models/*.pkl` (model + feature list + threshold), `pr/*.pkl`,
   `data_analysis/<seed>_data_analysis.csv`, `roc_curves/*.png`.

The variant under `21_weight/` differs in exactly three lines: it reads the full matrix rather
than the training split, uses `test_size=0.01`, and keeps all 36 features. It exists to produce
the importance matrix, which `w.py` parses into `data/importance/*_importance_500runs.csv`.

Verified bit-exact: re-running seeds 76289659, 66011438 and 92618952 reproduces the archived
per-fold AUC, threshold, TPR and FPR to the last printed digit under scikit-learn 1.0.2 - 15 folds,
no deviation.

`class_weight={1: 1}` in the archived scripts is a no-op, equivalent to `None`.

## S8 - validation, model selection, application

| script | purpose | feeds |
|---|---|---|
| `{vhh,vhvl}_valid.py` | score every trained model on the held-out split | Figure 3C |
| `best_{vhh,vhvl}.py` | pick the run to report, write the confusion counts | Figures 3D, 3E |

The final threshold is the `optimal_threshold` stored inside the selected `.pkl`: 0.5172 for the
nanobody model (seed 66011438, fold 2) and 0.6109 for the antibody model (seed 92618952, fold 4).
The manuscript's 0.611 is the antibody one, rounded.

**Read the validation numbers with care.** `*_valid.py` scores *every* trained model on
`New_*_valid_set.csv` - 102,500 evaluations for the nanobody model and 80,000 for the antibody
model - and the reported figures are a maximum over that sweep on the same set, not an independent
estimate. Across the sweep the median accuracy is 94.24 % and 90.42 %, against the selected
97.84 % and 92.52 %. The June-November 2025 external set is the only split never used for
selection.

---

## Conventions worth knowing before re-running anything

* Complex identifiers: see [`file_naming.md`](file_naming.md).
* Every script accumulates results with `open(..., 'w+')` and swallows exceptions with `continue`,
  so a partially failed complex is skipped silently. Always compare row counts against the
  expected 15 conformations per pair after re-running a stage.
* The energy scripts write one file per complex and per term; re-running a stage overwrites them.
* Experimental structures appear in the matrices as positive examples. For performance on AF3
  predictions alone, filter `pdb_id` on the `_AlphaFold3_` tag first.
