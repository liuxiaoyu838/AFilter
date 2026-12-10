# Data dictionary

Row and field counts for all 345 shipped tables are in
[`data_dictionary.csv`](data_dictionary.csv) (`path, lines, fields, delim, header`). This page
explains the formats you need in order to read them.

The complex identifier grammar is in [`file_naming.md`](file_naming.md).

---

## `data/modelling_matrices/no_relax_{vhh,vhvl}_interface_energies_5.csv`

The two tables the models are trained on. 43 columns:

| columns | contents |
|---|---|
| 1 | `pdb_id` |
| 2-6 | `RMSD_score, DockQ_score, F1_score, iRMSD_score, LRMSD_score` |
| 7-42 | 36 energy features, `{vhh,vhvl}_{Ab,Ag}_<term>` |
| 43 | `output`, the label |

**Select features by name, never by position.** The column order differs between the two files,
because the per-term tables were concatenated in directory order.

**The features are sums, not means.** Each value is the `<side>_total` column of the matching
per-term table: that term summed over the interface contact residues of that side. A sum scales
with the number of contact residues, so the feature partly encodes interface size. The per-residue
mean is in the same tables as `<side>_avg`, and is unused. Checked on all 147,060 cells: every one
equals the total.

**The experimental rows carry no quality metrics.** 339 nanobody and 892 antibody rows are
experimental structures; their `DockQ_score` and `iRMSD_score` fields hold `-` and their label is
`1` by construction.

| | nanobody | antibody |
|---|---|---|
| rows | 1,465 | 2,620 |
| AF3 predictions | 1,126 | 1,728 |
| SAbDab reference | 270 | 776 |
| external test | 69 | 116 |
| positive / negative | 769 / 696 | 1,577 / 1,043 |

Label rule: positive if `DockQ > 0.49 and iRMSD < 2.0`; negative if `DockQ <= 0.40 and
iRMSD >= 2.0`; the band between is excluded. It reproduces every label on all 2,854 labelled AF3
rows with zero disagreements, and the matrices contain no rows from the excluded band.

---

## `data/interface_energies/{vhh,vhvl}/{vhh,vhvl}_{Ab,Ag}_<term>.csv`

36 files per modality, one per side and REF2015 term, 1,509 and 2,722 rows. No header; five
fields per row:

```
<pdb_id>, "<side>_avg", <mean over interface residues>, "<side>_total", <sum over them>
```

The 18 terms: `fa_elec, fa_dun, hbond_sr_bb, hbond_lr_bb, hbond_bb_sc, hbond_sc, fa_atr, fa_rep,
fa_sol, rama_prepro, p_aa_pp, fa_intra_sol, yhh_planarity, fa_intra_rep, lk_ball_wtd, pro_close,
dslf_fa13, omega`.

Units are **Rosetta Energy Units**, not kcal/mol. The values are the unweighted per-residue terms
from `residue_total_energies`, so the REF2015 weights the extraction script sets decide which
terms are computed but not the magnitudes recorded.

`{vhh,vhvl}_score.csv` use the same key-value layout for `sc`, `packstat` and `dG`. Those three
are pipeline output only: they are not among the 36 modelling features and no figure in this
version of the manuscript uses them.

---

## `data/dockq_rmsd/`

| file | layout |
|---|---|
| `alphafold3_{vhh,vhvl}_rmsd.csv` | `<pdb_id>.pdb, <overall RMSD>` |
| `{vhh,vhvl}_dockq_score.csv` | semicolon-separated: `<pdb_id>.json;DockQ;v;F1;v;iRMSD;v;LRMSD;v` |
| `*_RMSD_DockQ_Energies.csv` | the per-prediction join: key, then alternating name/value pairs |
| `*_SAbDab_*.csv`, `*_rcsb_*.csv` | the same for the reference distribution and the external test set, without the DockQ block |

The key/value alternation means these files have **no header row** and an even number of fields
after the key. Parse by stepping in twos, not by position.

1,170 nanobody and 1,830 antibody predictions are scored. Restricted to the pairs that pass the
missing-residue check, that is 1,035 and 1,740 conformations over 69 and 115 PDB entries.

---

## `data/splits/New_{vhh,vhvl}_{train,valid}_set.csv`

38 columns: `pdb_id`, 36 features, `output`. The training sets keep the natural class ratio
(615/557 and 1,265/855); the validation sets are **downsampled to exactly 1:1** (139/139 and
214/214).

Two properties to keep in mind when reusing these splits:

1. **Pair-level overlap.** 58.5 % of nanobody and 51.1 % of antibody validation pairs also occur
   in training, because the split is over conformations rather than complexes. The antibody files
   also share 11 identifiers outright.
2. **Composition of the positives.** 44.6 % of nanobody and 54.7 % of antibody validation
   positives are experimental crystal structures, while every negative is an AF3 model.
3. **The models in `models/` were not trained on `*_train_set.csv`.** `RandomForest.py` reads the
   undivided pool, so all 278 and all 428 validation rows are also training rows — the same
   conformations. If you reuse these splits as splits, retrain; see
   [`../verification/IPTM.md`](../verification/IPTM.md).

---

## `data/af3_confidence/`

AF3 confidence scores for the 706 validation structures, from an **AF3Score** re-scoring of the
final no-relax coordinates (`random_seed=10`, one sample). These are not the confidences the
original AF3 generation runs emitted; for the 62 and 117 experimental positives there was no
generation run at all.

| file | contents |
|---|---|
| `{vhh,vhvl}_summary_confidences.jsonl` | one JSON record per structure, `{pdb_id, seed, sample, summary_confidences}`, the AF3Score output verbatim |
| `iptm_{vhh,vhvl}.csv` | 21 columns, tidy: `modality, pdb_id, pdb, label, source, role_method, n_chains, n_ab, n_ag, DockQ, iptm_abag_{max,mean,min}, iptm_global, ptm, ranking_score, has_clash, fraction_disordered, afilter_proba, in_val_fold` |

`iptm_abag_max` is the quantity Figure 3E uses: the largest `chain_pair_iptm` cell between an
antibody chain and an antigen chain, chains assigned by
`pipeline/s5_interface_energy/chain_roles.py`. At threshold 0.8 it reproduces all six published
ipTM figures exactly. `source` is `experimental` or `AF3`; `afilter_proba` is the deployed model's
score and `in_val_fold` says whether that model actually held the row out.

---

## `data/importance/{vhh,vhvl}_importance_500runs.csv`

500 rows x 36 columns, one row per training replicate, holding the mean decrease in impurity for
each feature. Column names carry the modality prefix (`vhh_Ab_fa_rep`).

Each row ends with a trailing comma, so a naive parse yields a 37th empty field. The column order
is the fixed list in `w.py`, which is **not** the importance order.

Mean ranking over the 500 runs:

| rank | nanobody | antibody |
|---|---|---|
| 1 | `Ab_fa_rep` 0.3173 | `Ab_fa_rep` 0.3617 |
| 2 | `Ag_fa_rep` 0.2209 | `Ag_fa_rep` 0.2586 |
| 3 | `Ab_hbond_bb_sc` 0.0485 | `Ag_omega` 0.0490 |
| 4 | `Ag_hbond_bb_sc` 0.0460 | `Ab_hbond_sc` 0.0405 |
| 5 | `Ab_fa_intra_rep` 0.0357 | `Ab_fa_intra_rep` 0.0302 |

`rama_prepro` ranks 26th and 29th of 36 for nanobodies and 18th and 21st for antibodies, and
appears in none of the top-10 sets the released models use.

---

## `data/model_eval_logs/`

| file | rows | layout |
|---|---|---|
| `{vhh,vhvl}_RF_models.csv` | 102,500 / 80,000 | `model_path, false_count, all_false, true_count, all_true` |
| `s8_best_*_RF_model_log.csv` | 1 | the same, for the selected run |
| `s8_best_*_{true,failed}.csv` | - | correctly and incorrectly classified validation rows |

`false_count` is the true-negative count and `true_count` the true-positive count, so
accuracy = `(false_count + true_count) / (all_false + all_true)`.

`model_path` keeps the original absolute paths. They are data, not code, and are left untouched so
the logs stay traceable.

---

## `data/external_test/{vhh,vhvl}/<pdb>/`

12 complexes per modality, 15 conformations each.

| file | layout |
|---|---|
| `Final_Log.csv` | `<id>, <true label>, [<prediction>], [<probability>]` |
| `DockQ_log.csv` | `<id>, "DockQ", v, "iRMSD", v` |

---

## `data/neuromab/neuromab_685_predictions.csv`

685 rows, three fields: `<id>, [<prediction>], [<probability>]`. There is **no** true-label
column: these are predictions for antibodies of unknown structure. Identifiers are
`fold_<clone>_<seed>_model_<n>`, covering 46 clones. 149 rows exceed 0.611, and 19 clones have no
conformation above it; the count is the same at 0.609.

---

## `data/figure_source/`

183 tables extracted from the GraphPad Prism project files, one CSV per panel of this manuscript.
The archive holds 222 such files in all; the ones belonging to the separate AFilter 2.0 study
(MM-PBSA, the perceptron, SASA, steered-MD pulling, the CXCR2 designs) and the sc / packstat / dG
panels that this version no longer shows are not included.

`_inventory.json` maps each CSV back to its source `.pzfx` file, the table title inside it, and
the column names with their row counts.

Column names come from Prism and repeat (`Failed`, `Succeed`, `Failed`, ...) when a panel has
several groups, so **read these files positionally**, in the column order `_inventory.json` gives.

---

## `data/curation/`

| file | contents |
|---|---|
| `sabdab_summary_all_raw.tsv` | the SAbDab export: 19,219 rows over 9,780 unique PDB entries |
| `SAbDab_max95_non_redundant.csv` | the non-redundant index: 3,245 entries, 3,246 lines |
| `new_sabdab.csv` | after the resolution, antigen-type and scFv filters: 2,666 rows over 1,473 PDB entries |
| `rcsb_true_{1,2}.csv` | after chain-identifier cleaning: 1,473 and 1,458 entries |
| `completeness_*_log.csv` | the entries the missing-residue check rejected |

`rcsb_true_1.csv` contains four PDB identifiers corrupted into scientific notation
(`7.00E+72`, `7.00E+53`, `5.00E+94`, `6.00E+56`) by a spreadsheet round trip. Guard against this
when re-reading these files.

---

## `models/`

`{vhh,vhvl}_seed<seed>/random_forest_model_iteration_<seed>_fold_<k>.pkl`. Each is a joblib dict:

```python
{"model": RandomForestClassifier, "features": [10 column names], "optimal_threshold": float}
```

Written by **scikit-learn 1.0.2**; they do not load under 1.9+. The deployed models are
`vhh_seed66011438` **fold 2** and `vhvl_seed92618952` **fold 4**. Each fold carries its own
`optimal_threshold`, the smallest false positive rate at which the true positive rate still
reaches 90 % on that fold, so the thresholds are not interchangeable:

| run | fold 0 | fold 1 | fold 2 | fold 3 | fold 4 |
|---|---|---|---|---|---|
| `vhh_seed66011438` | 0.4864 | 0.7137 | **0.5172** | 0.4392 | 0.5449 |
| `vhh_seed76289659` | 0.6443 | 0.4534 | 0.4873 | 0.4462 | 0.4674 |
| `vhvl_seed92618952` | 0.6294 | 0.6910 | 0.5922 | 0.5427 | **0.6109** |

The 0.6109 the manuscript prints as 0.611 is the **antibody** model's threshold, and it is the one
the NeuroMab application uses.
