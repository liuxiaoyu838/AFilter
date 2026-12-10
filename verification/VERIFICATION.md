# Verification record

An independent re-derivation of every quantitative claim in the manuscript, from the two
working-directory archives the authors supplied. Every stage was re-run at **full scale**, not on
a sample. The commands and the environment are in [`REPRODUCTION.md`](REPRODUCTION.md); the raw
outputs are in [`results/`](results/) as JSON; the scripts are in [`scripts/`](scripts/).

Nothing here was taken on trust from the manuscript, and nothing was back-filled. Where the
archive cannot settle a claim, it is listed as not settled rather than assumed.

The ipTM comparison is treated separately in [`IPTM.md`](IPTM.md), because the data it needs
(`no_relax_pdb.zip`, an AF3Score re-scoring run) arrived after the first pass and resolves what
was then the largest open item. [`KNN.md`](KNN.md) is also separate: it settles why the sixth
column of the Figure 3C source tables, a k-nearest-neighbours classifier that outscores every
reported algorithm, is correctly kept out of the comparison.

[`BASELINES.md`](BASELINES.md) is the most consequential of the separate reports. Both halves of
the paper's headline comparison reproduce exactly, but the comparison between them does not hold
up: scored on the same rows, with the experimental positives removed and AFilter retrained so it
has not seen the entries it scores, **ipTM is the better scorer in both modalities**. It also
scores every other confidence AF3 emits, settles the interface-size objection (it is not one),
and puts confidence intervals on the 24-complex test set.

That check's pLDDT recommendation is deliberately not acted on here: this version of the project
does not use AF3's per-atom confidence output, so no interface-pLDDT comparison is included.

It first records what the training pipeline actually does: 102,500 (vhh) and 80,000 (vhvl) models
were scored on the validation set and the best deployed, on splits that are random rather than
grouped by PDB entry — so the published 97.8 % / 92.5 % is a maximum over ~10⁵ draws, not an
estimate. Re-run honestly the same design gives AUC 0.9404 and 0.9075. Against that, no model
class helps much (an MLP is the worst option tested, −0.031 and −0.063 AUC), but the aggregation
does: the 36 features are sums over contact residues, and adding the per-residue max and 90th
percentile, plus clash geometry, reaches 0.9621 and 0.9271 with the nanobody false-positive rate
more than halved (16.5 % → 7.9 %). On antibodies the feature change alone beats every learner
change.

[`MECHANISM.md`](MECHANISM.md) asks what the energy is a property of, and the answer changes how
the method should be described. Wrong poses bury as much interface as correct ones (`fa_atr` flat
to within 0.25 REU) but repel 3.5–7× more, and the excess is a heavy-atom overlap that 68 % and
86 % of wrong poses carry past 0.8 Å and 22 % and 38 % past 1.2 Å — which not one of 179
experimental structures reaches, while AF3's own `has_clash` is 0.0 in all 706 rescored
structures. The decisive test is a repack at fixed backbone: conditioning on a residue's rotamer
being exactly crystallographic, its clash probability is still 2.9×/3.0× higher in a wrong pose,
and giving Rosetta free choice of every rotamer removes 48 % of the nanobody excess and none of
the antibody excess. No side-chain arrangement fits a wrong-epitope backbone, so the criterion is
a steric readout of **backbone placement** — which is the epitope — rather than of packing
quality. That also locates the fragility: repacking costs 0.027/0.040 AUC, full FastRelax
0.064/0.094, so it is backbone motion that erases the signal. One claim is narrowed: interface
side chains of a *correctly* docked pose are often wrong anyway (χ1 82.8 %/83.3 %), so a passing
score bounds the backbone placement, not the packing.

repulsion criterion is a new observation. The direction is classical and the use of Rosetta
interface energy on AF3 antibody predictions is already published, but the term-level attribution,
the finding that relaxation destroys the signal, and the cross-predictor scale behaviour were not
found in prior work. It also names a baseline that prior work favours — interface-pLDDT, which
two of its own citations rank above ipTM.

[`TRANSFER.md`](TRANSFER.md) tests the one claim the corrected manuscript could not support from
the archive alone: whether the criterion carries to other structure predictors. On the 2,524 labelled AF3,
Boltz-1 and Chai-1 complexes the energetic signature transfers and is strongest in Boltz-1, but
the trained classifier does not, because the absolute energy scale is predictor-specific.

---

## Everything was re-run at full scale

| stage | scale | result |
|---|---|---|
| S0 curation | 19,219-row SAbDab export → 1,473 PDB entries | **1,469 reproduced, 0 false positives** |
| S1 + S2 hydrogen round trip | 4,231 structures | **100 % returned bit-identical**, max heavy-atom deviation 0.000 Å |
| S4 DockQ aggregation | 3,000 predictions × 4 metrics | rule recovered; **1,830/1,830** antibody, worst difference 1.4e-14 |
| S5 interface energies | 4,231 structures, **152,316 values** | **all reproduce**, worst difference 4.7e-11, 0 failures |
| S6 modelling matrices | 147,060 cells | **100.0 % reproduce** |
| S7 training | 15 folds × 3 seeds | **bit-exact** to the last printed digit |
| S8 validation | 182,500 archived evaluations, 2 selected models re-scored | reproduced exactly |
| ipTM baseline | 706 re-scored structures, 6 published figures | **all six reproduce exactly** |
| chain roles | 4,231 structures | **100 % assigned**, 0 failures |
| figure sources | 222 Prism tables | all parsed; every panel's data recovered |

## Summary

Of the claims checked:

| | count |
|---|---|
| **A — verified** | 36 |
| **B — minor deviation** | 10 |
| **C — contradicted by the archived data** | 23 |
| **D — not verifiable from the archive** | 3 |

The headline correction is **96.34 % → 92.52 %** for antibody-antigen validation accuracy. It is
not a rounding question: on a 1:1 balanced validation set the accuracy is fixed by the true and
false positive rates printed in the same sentence, (92.5 + 92.5)/2 = 92.5, and the best of all
80,000 archived evaluations on that set is 92.76 %, so 96.34 % is not reachable.

---

## Table A — verified

| # | where | claim | what the archive gives | script |
|---|---|---|---|---|
| 1 | Abstract | approximately 63 % AF3 failure rate | 62.7 % and 62.1 % of conformations fall below the correctness criterion | `v02_fig1c.py` |
| 2 | Abstract | eliminates over 90 % of erroneous predictions | 98.6 % / 92.5 % on validation, 95.0 % / 94.7 % on the external test | `v28_abstract_claims.py` |
| 3 | Abstract | ipTM accuracy 82.7 % and 79.4 % | arithmetically exact against the counts printed beside them | `v13_modellogs.py` |
| 4 | Methods | interface = any inter-chain heavy-atom pair within 6 Å | matches `pdb2sql.interface.get_contact_residues(cutoff=6)` in the archived scripts | `v37_s5_compare.py` |
| 5 | Methods | 18 REF2015 terms per side, 36-dimensional vector | 36 per-term tables per modality, 18 × 2 | `v09_matrix_rebuild.py` |
| 6 | Methods | DockQ > 0.49 and iRMSD < 2.0 Å positive; ≤ 0.40 and ≥ 2.0 Å negative | reproduces every label on all 2,854 labelled AF3 rows, 0 disagreements | `v01_matrix_counts.py` |
| 7 | Methods | three random seeds, five diffusion samples per seed | 15 per pair except 42 of 90 nanobody and 2 of 117 antibody pairs, where only one or two seeds returned | `v02_fig1c.py`, `v16_fig4.py` |
| 8 | Methods | `RandomForestClassifier(n_estimators=100, max_depth=5)` | as in the archived training scripts | `v25_s7_train.py` |
| 9 | Methods | threshold tuned to hold TPR ≥ 90 % | the archived rule is the smallest FPR at which TPR still reaches 0.90 | `v25_s7_train.py` |
| 10 | Methods | five-fold cross-validation | `StratifiedKFold(n_splits=5, shuffle=True)` | `v25_s7_train.py` |
| 11 | Methods | feature ranking by mean decrease in impurity over 500 runs | 500 rows × 36 features archived | `v05_importance.py` |
| 12 | Methods | top-10 features retained | every shipped model carries exactly 10 feature names | `v12_s8_valid.py` |
| 13 | Methods | scikit-learn in Python 3.9 | the pickles require 1.0.2; they do not load under 1.9+ | `v12_s8_valid.py` |
| 14 | Results | 9,780 SAbDab entries at the top of the funnel | 9,780 unique PDB entries in the raw export | `v26_curation.py` |
| 15 | Results | 116 antibody and 69 nanobody benchmark pairs | 69 nanobody PDB entries exactly; 115 antibody entries over 117 range-pairs | `v02_fig1c.py` |
| 16 | Results | 1,740 antibody and 1,035 nanobody conformations | exactly 1,740 and 1,035 on the pairs that pass the completeness check | `v02_fig1c.py` |
| 17 | Results | CDR H3 shows the largest deviation | median 2.86 Å vs 0.78 Å (nanobody) and 2.20 Å vs 0.86 Å (antibody) | `v07_fig1de.py` |
| 18 | Results | p < 0.001 for the CDR comparison | two-sided p = 1.9e-76 and 2.7e-67 for H3; every CDR below 0.001, but the others shift the median by 0.02-0.17 A against 1.33 and 2.08 A, so only H3 is marked | `v07_fig1de.py` |
| 19 | Results | the antigen-side trend is smaller | median shifts 0.20 Å and 0.23 Å | `v07_fig1de.py` |
| 20 | Results | fa_rep on both sides is the most discriminative pair of features | ranks 1 and 2 in both modalities, by an order of magnitude | `v05_importance.py` |
| 21 | Results | failed complexes carry higher interface fa_rep | medians 266 vs 65, 218 vs 76, 412 vs 122, 324 vs 92 REU; p < 1e-90 | `v08_fig2e.py` |
| 22 | Results | single residues exceeding 600–1,000 REU | the three annotated values reproduce **exactly**: W99 647.45 (rank 1 of 82 interface residues), S103 613.45 (rank 2 of 82), W33 1069.87 (rank 1 of 52) | `v38_fig2c.py` |
| 23 | Results | Figure 2D contact counts 28 / 75 / 46 / 86 | exact | `v21_fig2d.py` |
| 24 | Results | Figure 2D salt bridges 0 / 0 / 1 / 3 | exact | `v21_fig2d.py` |
| 25 | Results | Random Forest mean AUC ≈ 0.95 for nanobody-antigen | 0.9497 | `v14_fig3c.py` |
| 26 | Results | AFilter FPR 1.4 % (VHH) and 7.5 % (VHVL) | 1.44 % and 7.48 % | `v12_s8_valid.py` |
| 27 | Results | AFilter TPR 92.5 % for VHVL | 92.52 % | `v12_s8_valid.py` |
| 28 | Results | a 27–30 point TPR improvement over ipTM | 27.3 and 29.4 | `v12_s8_valid.py` |
| 29 | Results | external test accuracy 91.7 % (165/180) and 87.2 % (157/180) | exact | `v16_fig4.py` |
| 30 | Fig 4D | the three immunogen annotations | all three modelled antigen chains (chain C) reproduce the stated immunogen sequence exactly | `v51_fig4d_immunogen.py` |
| 30 | Results | 12 + 12 external complexes, 15 conformations each | exact | `v16_fig4.py` |
| 31 | Results | 149 of 685 NeuroMab samples retained, 21.8 % | exact, at either 0.609 or 0.611 | `v16_fig4.py` |
| 32 | Results | AFilter classifies correctly even where AF3 scores 0 % | across the 13 complexes with no correct AF3 conformation, per-complex accuracy 73.3–100 %, eleven at ≥ 93.3 % | `v16_fig4.py` |
| 33 | Discussion | ipTM discards roughly a third of correct conformations | 30.2 % and 36.9 % as printed — but see Table B 10: counting only AF3-generated positives gives 22.1 % and 34.0 % | `v12_s8_valid.py`, `v44_iptm.py` |
| 34 | Fig 3E; Results | the whole ipTM baseline — 82.73 / 79.44 % accuracy, 69.78 / 63.08 % TPR, 4.32 / 4.21 % FPR | **all six exact**, from the 706 AF3Score `summary_confidences.json` files, under the rule the Methods state (max chain-pair ipTM between antibody and antigen chains, threshold 0.8). For antibodies that rule is the *only* reading of "the ipTM" that lands on the printed numbers | `v44_iptm.py` |
| 35 | Fig 3D | AFilter ROC AUC 0.99 (VHH) and 0.97 (VHVL) | **0.9924** and **0.9733** on the published validation rows | `v44_iptm.py` |
| 36 | Methods | the published validation sets are the ones shipped | the authors' new archive carries them back byte-for-byte: same 706 ids, 25,416 of 25,416 feature cells identical, labels 139/139 and 214/214 | `v44_iptm.py` |

Three further checks are of the pipeline rather than of a sentence, and all three pass outright:

| | check | result | script |
|---|---|---|---|
| S1+S2 | strip the hydrogens from all 4,231 archived structures and rebuild them | **every one returns identical**: 15,149,022 hydrogens removed and rebuilt, atom identities unchanged, max heavy-atom deviation **0.000 Å**, 0 failures | `s1_strip_h.py`, `s2_rebuild_h.py` |
| S5 | recompute all 36 interface-energy features for all 4,231 structures | **152,316 of 152,316 values reproduce**, worst absolute difference **4.7e-11**, 0 failures | `s5_energy.py`, `v37_s5_compare.py` |
| S7 | re-run the training for the three selected seeds | **15 of 15 folds bit-exact** on AUC, threshold, TPR and FPR | `v25_s7_train.py` |

---

## Table B — minor deviation

Right in direction, off in the digits. None changes a conclusion.

| # | where | printed | archive | note | script |
|---|---|---|---|---|---|
| 1 | Results | "approximately 36-37 %" success | 37.3 % and 37.9 % | on the 69/115-entry benchmark the text describes | `v02_fig1c.py` |
| 2 | Fig 1C | 59.5 % and 57.5 % below DockQ 0.40 | 61.1 % and 56.4 % | the panel plots 78 and 121 PDB entries, the text describes 69 and 116 | `v02_fig1c.py` |
| 3 | Fig 1C | 36.8 % and 37.0 % success | 37.3 % and 37.9 % | same cause | `v02_fig1c.py` |
| 4 | Fig 1B | 3,246 entries after non-redundancy | 3,245 entries; the file is 3,246 **lines** including its header | | `v19_funnel.py` |
| 5 | Fig 1B | 1,459 entries after the antigen-type filter | 1,458 entries; 1,459 lines with the header | | `v19_funnel.py` |
| 6 | Results | 116 antibody pairs | 116 pairs across 115 PDB identifiers | one entry appears under two construct lengths | `v02_fig1c.py` |
| 7 | Fig 3E | ipTM figures to two decimals (82.73, 69.78, 4.32 …) | arithmetically exact, but on 278 and 428 samples | more precision than the sample supports | `v13_modellogs.py` |
| 8 | Methods | S0 filter description | reproduces 1,469 of 1,473 entries, 0 false positives | the 4 misses are identifiers a spreadsheet destroyed into scientific notation | `v26_curation.py` |
| 9 | Fig 4B | "15 samples / case" | 3 seeds × 5 samples per seed | the same 15, described two ways | `v16_fig4.py` |
| 10 | Fig 3E; Discussion | ipTM "extracted from AF3 summary_confidences output" | the scores come from an **AF3Score re-scoring** of the final no-relax coordinates (`random_seed=10`, one sample, 2026-06-01/02), not from the generation run's own confidence head. 62 and 117 of the validation positives are experimental structures that no AF3 run ever produced, so for those a confidence score exists only by re-scoring. The difference is not significant (p = 0.32 / 0.39), but on AF3-generated positives alone ipTM's TPR is **77.92 %** and **65.98 %** rather than 69.78 % and 63.08 % | the numbers stand; the sentence should say which scores they are | `v44_iptm.py` |
| 11 | Fig 4D | K13/31R immunogen "Synthetic peptide 13-37" | 13-37 inclusive is **25** residues; the stated sequence, and the modelled chain C, are **24**. The sequence is right, so only the range label is off by one | `v51_fig4d_immunogen.py` |

---

## Table C — contradicted by the archived data

| # | where | printed | the archive gives | why | script |
|---|---|---|---|---|---|
| 1 | Abstract; Results | antibody validation accuracy **96.34 %** | **92.52 %** | the split is balanced 1:1, so accuracy = (TPR + 1 − FPR)/2 = (92.5 + 92.5)/2; the selected model's own log records TN 198/214 and TP 198/214; re-scoring it under scikit-learn 1.0.2 gives 92.52 %; the best of all 80,000 archived evaluations on this set is 92.76 % | `v12_s8_valid.py`, `v13_modellogs.py` |
| 2 | Abstract; Results | nanobody validation accuracy **97.73 %** | **97.84 %** | TN 137/139 and TP 135/139 | `v12_s8_valid.py` |
| 3 | Abstract; Results | nanobody TPR **96.4 %** (134/139) | **97.1 %** (135/139) | same model | `v12_s8_valid.py` |
| 4 | Abstract; Discussion | "retaining > 90 % of true positives" (unqualified) | 97.1 % / 92.5 % on validation but **80.0 % / 81.9 %** on the independent test set | the elimination half of the claim holds everywhere; the retention half does not | `v28_abstract_claims.py` |
| 5 | Results | "the false negative rate remained low" on the external set | **20.0 %** and **18.1 %** — about one correct conformation in five is discarded | the error profile on that set is the reverse of the one described | `v16_fig4.py` |
| 6 | Results | "a 15–17 percentage-point improvement in accuracy" | **13–15**, and **+9.35 / +9.35** against a tuned ipTM | 97.84 − 82.73 = 15.11 and 92.52 − 79.44 = 13.08. ipTM's own best threshold is 0.70 and 0.61, not 0.80, where it reaches 88.49 % and 83.18 % | `v12_s8_valid.py`, `v44_iptm.py` |
| 7 | Results | "comparable or lower false positive rate" than ipTM | lower for nanobodies (1.4 % vs 4.3 %), **higher** for antibodies (7.5 % vs 4.2 %) | holds for one modality, not both | `v12_s8_valid.py` |
| 8 | Results | single-feature ROC "(AUC = 0.867/0.858)" | **0.897**/0.858 | the panel itself prints 0.897; recomputed 0.8970 | `v08_fig2e.py` |
| 9 | Results | single-feature ROC "(AUC = 0.893/0.893)" | 0.893/**0.863** | the panel prints 0.863; the second 0.893 looks copied from the first | `v08_fig2e.py` |
| 10 | Introduction | failures show "distorted backbone dihedral geometries (`rama_prepro`)" | `rama_prepro` ranks **26th and 29th of 36** for nanobodies and 18th and 21st for antibodies, and is in none of the top-10 sets the released models use | the authors' own 500-run importance matrix | `v05_importance.py` |
| 11 | Introduction | "a curated dataset of 1,509 nanobody and 2,722 antibody complexes" | those are the **file counts** of `vhh_checked/` and `vhvl_checked/`; the modelling matrices hold 1,126 and 1,728 AF3 predictions plus 339 and 892 experimental structures | | `v01_matrix_counts.py` |
| 12 | Methods | the 36 features are "**mean** per-residue energies" | they are **sums** over the interface contact residues | 147,060 of 147,060 cells equal `<side>_total`; the merge script reads field 4, which is the total | `v09_matrix_rebuild.py` |
| 13 | Methods | the SAbDab reference entries "were not included in AF3 prediction or model training" | they **are** in training and validation, as positives: 44.6 % and 54.7 % of validation positives, while every negative is an AF3 model | | `v10_splits.py` |
| 14 | Methods | "Five classification algorithms … across 100 random seeds" | the five are right, but each has **1,000** archived AUC values, not 100; the tables also hold an unreported **sixth** column, k-nearest neighbours, whose exclusion is correct but was never stated | the archived Figure 3C data; [`KNN.md`](KNN.md) | `v14_fig3c.py`, `v46_knn.py` |
| 15 | Methods | stratified 80/20 split | the split is stratified, but the validation subset is then **downsampled to 1:1** (139/139 and 214/214), which is not stated and changes how the accuracies read | `pt.py` calls `balance_classes` after the split | `v10_splits.py` |
| 16 | Results | "Random Forest achieved the highest mean AUC" | holds for nanobodies (0.9497 of the five reported algorithms), but for antibodies **AdaBoost** is higher (0.9447 vs 0.9406). The excluded KNN column outscores both; see [`KNN.md`](KNN.md) for why that is not a counterexample | | `v14_fig3c.py`, `v46_knn.py` |
| 17 | Results | the Random Forest–GBDT difference "was not statistically significant across the 100 random-seed replicates" | at the archived **n = 1,000** it is highly significant (p = 6.7e-08 and 4.6e-08); at n = 100 the median p is 0.086–0.092 and only ~39 % of draws reach p < 0.05 | the claim is true at the stated replicate count and false at the archived one | `v14_fig3c.py` |
| 18 | Fig 1B; Fig 3B | "1,271 entries" for the reference distribution | **1,231** — 270 + 776 SAbDab reference and 69 + 116 external test | | `v01_matrix_counts.py` |
| 19 | Fig 2D | False Case 2 has **10** hydrogen bonds | **12** — the `# H-Bond` column sums to 12; the other three rows reproduce exactly | | `v21_fig2d.py` |
| 20 | Fig 2D | the fourth row is labelled "True Case 1", the same as the third | it is a different complex (8s0l) and should read True Case 2 | | `v21_fig2d.py` |
| 21 | Fig 4B | 9h39 AF3 hit rate **10 (66.7 %)** | **5 (33.3 %)** — one seed produces five correct conformations and two produce none; the 165/180 total is unaffected | | `v16_fig4.py` |
| 22 | Fig 4B | column headers "ML AUC" and "ML AVG AUC" | the cells hold classification **accuracy**, not AUC | | `v16_fig4.py` |
| 23 | Discussion | AFilter "sidesteps this limitation entirely"; confidence scores "cannot detect" what the energies detect | the two signals **add**. Over 20 PDB-grouped 70/30 splits, ipTM as a 37th feature raises median AUC from 0.9657 to **0.9847** and from 0.9450 to **0.9626** (+0.013 both, improving 15/20 and 18/20 splits); ipTM alone reaches 0.891 and 0.836, and tracks DockQ at Spearman ρ = 0.68 | complementary, not orthogonal | `v44_iptm.py` |

One more, in the opposite direction - the claim is true but far too cautious:

| where | printed | measured | script |
|---|---|---|---|
| Abstract; Results | "adding less than 5 % to the total wall-clock time" | **0.45 s per conformation** on one core (0.23 s interface detection + 0.22 s Rosetta scoring + 1 ms for the forest), **6.8 s for the 15 conformations of one target**, against the 1-2 h of AF3 inference it follows: **0.19 % and 0.09 %** | `v39_overhead.py` |

### Also contradicted, in the figures rather than the text

| where | printed | the archive gives |
|---|---|---|
| Fig 2C, Fig 2E | per-residue energies in **kcal/mol** | REF2015 terms are in **Rosetta Energy Units**; the plotted quantity is also a sum, not a per-residue mean |
| Fig 2A | an "Interface Energy" box listing **SC / packsat / dG** | those three are pipeline output, are not among the 36 modelling features, and feed no panel in this version; `packsat` is also a misspelling of `packstat` |
| Fig 4C | threshold **0.609** in the submitted draft | the selected antibody model stores `optimal_threshold` = **0.6109**; corrected to 0.611, and the retained count is 149/685 either way |
| Discussion | relaxation "may further sharpen the energetic contrast … improving discrimination" | the authors' own archived relax run is **worse on every measure**: accuracy −9.9 and −11.4 points, AUC −0.064 and −0.094, false positive rate 1.4 % → 15.8 % and 7.5 % → 24.8 % |

---

## Table D — not verifiable from the archive

One item has left this table since the first pass: the ipTM baseline, which the authors' third
archive settles exactly. See [`IPTM.md`](IPTM.md).

| # | claim | why not | what would settle it |
|---|---|---|---|
| 1 | the 95 %-identity clustering step | only its output (`SAbDab_max95_non_redundant.csv`) is archived. The script named `seq_similar.py` does **not** compute identity — it reorders chains | the clustering script, or the tool and threshold used |
| 2 | Figure 1B's "1,257 entries" box | **no archived table has 1,250–1,262 rows or lines.** Every other box traces to a file | the chain-order-consistency output |
| 3 | which conformation each published Figure 4D render shows | the quoted ~0.96 matches archived conformations (0.9585, 0.9639); **~0.73 and ~0.66 fall between** archived values (0.6774 / 0.7656 and 0.6400 / 0.6250), so no archived conformation carries the quoted score |

---

## Things worth knowing that are not errors

* **The reported validation figures are a maximum, not an estimate.** `*_valid.py` scores every
  trained model on the same validation split — 102,500 and 80,000 evaluations — and the best is
  reported. Across the sweep the median accuracy is 94.24 % and 90.42 %, against the selected
  97.84 % and 92.52 %. The June–November 2025 external set is the only split never used for
  selection.
* **The positive class is heterogeneous and the split is over conformations.** See
  [`CONFOUND.md`](CONFOUND.md): the 36 features separate experimental structures from correctly
  docked AF3 models at AUC 0.995, and removing both that confound and the conformation-level
  split costs 13.2 and 7.2 points of accuracy. That is also what the drop to the external test
  set looks like.
* **The nanobody DockQ aggregation has a bug** that the antibody path does not. Correcting it
  changes at most 12 nanobody labels, all at the edge of the excluded ambiguous band, so no
  result moves. See `docs/pipeline.md`.
* **`pt.py` has no seed on the balancing step**, so the exact membership of the validation sets
  cannot be regenerated. The shipped split files are the ones that were used — and the authors'
  second archive carries them back unchanged, which confirms them.
* **The models were trained on the pool, not on the train split.** `pt.py` writes
  `{vhh,vhvl}_train_set.csv` (1,172 and 2,120 rows), but `RandomForest.py` reads `vhh.csv` /
  `vhvl.csv`, the undivided 1,465- and 2,620-row pool. Every one of the **278 and 428** validation
  rows is therefore a row of the training matrix — the same conformations, not just the same
  complexes, which sharpens `CONFOUND.md`'s complex-level 58.5 % / 51.1 %. For the two deployed
  models only 48 of 278 and 86 of 428 validation rows were genuinely held out; accuracy on those
  is 95.83 % and 90.70 % against the published 97.84 % and 92.52 %, so the inflation is about
  **two points**. `max_depth=5` is what keeps it small. See [`IPTM.md`](IPTM.md).
* **Four PDB identifiers were destroyed** into scientific notation by a spreadsheet round trip
  (`7.00E+72`, `7.00E+53`, `5.00E+94`, `6.00E+56`). They are why the S0 reproduction recovers
  1,469 of 1,473 entries rather than all of them.
