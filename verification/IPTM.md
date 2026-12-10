# The ipTM baseline, recomputed

`verification/scripts/v44_iptm.py` · results in `verification/results/v44_iptm.json` and
`verification/results/iptm_{vhh,vhvl}.csv`

The first verification pass could not check the ipTM comparison at all: an exhaustive scan of the
19,493 archived files found ipTM in exactly **18** `summary_confidences.json` files, all belonging
to three Figure 1 demonstration complexes, and none belonging to a benchmark prediction. The
authors have since supplied `no_relax_pdb.zip` (3.98 GB, CRC OK), which contains an **AF3Score**
re-scoring run over the validation structures. That closes the gap.

## What the new archive contains

| | |
|---|---|
| `{vhh,vhvl}.csv` | 278 and 428 rows — **byte-for-byte the published validation sets**: same ids, same 36 feature values (25,416 of 25,416 cells identical), same labels, 139/139 and 214/214 |
| `{vhh,vhvl}/*.pdb` | the 706 structures that were re-scored |
| `{vhh,vhvl}_output/af3score_outputs/<id>/seed-10_sample-0/summary_confidences.json` | **706 of 706 present**, every one parsed, all fields populated |
| `{vhh,vhvl}_checked/*.pdb` | 1,509 + 2,722 = the full 4,231-structure set already verified |
| `.../confidences.json` | 706 full PAE/PDE matrices, 7.0 GB |
| `logs/af3score/*.out` | AF3Score on CPU, `random_seed=10`, 11–82 s per structure, 706/706 written, 0 failures |

One stale file: `af3score_outputs/failed_records.txt` lists all 278 and all 428 records as
"missing pdb file". It is from a first attempt made before `copy.py` populated `vhh/` and `vhvl/`;
the successful re-run wrote the outputs without clearing it. Every record it calls failed has a
complete output directory.

The 706 structures are the **validation set**, so coverage is 100 % of what the ipTM claim needs —
not of the 4,231-structure corpus, which ipTM is never applied to in the manuscript.

## The claim reproduces exactly

Methods: *"ipTM-based classification used the maximum chain-pair ipTM value between antibody and
antigen chains extracted from AF3 summary_confidences output"*, threshold 0.8. Applying exactly
that, with antibody/antigen chain roles derived from the structures by
`pipeline/s5_interface_energy/chain_roles.py`:

| | printed | recomputed | |
|---|---|---|---|
| VHH accuracy | 82.73 % | **82.73 %** | TP 97, FN 42, FP 6, TN 133 |
| VHH TPR | 69.78 % | **69.78 %** | |
| VHH FPR | 4.32 % | **4.32 %** | |
| VHVL accuracy | 79.44 % | **79.44 %** | TP 135, FN 79, FP 9, TN 205 |
| VHVL TPR | 63.08 % | **63.08 %** | |
| VHVL FPR | 4.21 % | **4.21 %** | |

All six figures, both modalities, to every printed digit. The Methods sentence is also *uniquely*
right: for antibodies the four plausible readings of "the ipTM" diverge, and only the stated one
lands on the published numbers.

| VHVL, threshold 0.8 | accuracy | TPR | FPR |
|---|---|---|---|
| **max chain-pair Ab–Ag** (as stated) | **79.44 %** | **63.08 %** | **4.21 %** |
| mean chain-pair Ab–Ag | 77.57 % | 57.48 % | 2.34 % |
| min chain-pair Ab–Ag | 75.70 % | 52.34 % | 0.93 % |
| the global `iptm` field | 76.87 % | 75.70 % | 21.96 % |

Figure 3D's AFilter ROC also reproduces on the same rows: **AUC 0.9924** for nanobody-antigen and
**0.9733** for antibody-antigen, against the printed 0.99 and 0.97. ipTM on the same rows reaches
AUC 0.891 and 0.836.

**Table D item 1 of the verification record is therefore resolved**: verified, not unverifiable.

## Four things the comparison does not say

### 1. The ipTM values are a re-scoring, not AF3's own confidence

The logs show AF3Score run on 2026-06-01/02 over the **final no-relax coordinates**, one sample at
`random_seed=10`. These are not the confidences the original AF3 generation run emitted. For
44.6 % and 54.7 % of the validation positives — the 62 and 117 experimentally determined
structures — there never was an AF3 generation run, so a confidence score for them can only come
from re-scoring a crystal structure. The manuscript should say which it reports.

It does not bias the result much, but it does bias it in the paper's favour for nanobodies:

| | n | median ipTM | passes 0.8 |
|---|---|---|---|
| positives, experimental | 62 / 117 | 0.839 / 0.846 | 59.7 % / 60.7 % |
| positives, AF3-generated | 77 / 97 | 0.864 / 0.822 | **77.9 % / 66.0 %** |
| negatives (all AF3) | 139 / 214 | 0.117 / 0.188 | 4.3 % / 4.2 % |

The difference between the two kinds of positive is not significant (Mann-Whitney p = 0.32 and
0.39), but counting only the positives AF3 actually produced raises ipTM's TPR from 69.78 % to
**77.92 %** for nanobodies and from 63.08 % to **65.98 %** for antibodies. So the Discussion's
*"ipTM discards approximately 30–37 % of correctly docked conformations"* becomes **22 % and
34 %** once re-scored crystal structures are excluded.

### 2. Threshold 0.8 is not ipTM's best threshold

0.8 is the AF3 community convention, so it is a defensible choice, but it is not where ipTM
performs best on this data:

| | AFilter | ipTM @ 0.8 | ipTM at its own best threshold |
|---|---|---|---|
| VHH | 97.84 % | 82.73 % (thr 0.80) | **88.49 %** (thr 0.70) |
| VHVL | 92.52 % | 79.44 % (thr 0.80) | **83.18 %** (thr 0.61) |

Against a tuned ipTM the accuracy advantage is **+9.35 and +9.35 points**, not the 13–15 that the
corrected figures give at 0.8 (and not the 15–17 the manuscript prints). Worth stating, because a
reviewer will tune the baseline.

### 3. Under AFilter's own threshold rule, ipTM collapses — the paper undersells its case

AFilter's threshold is chosen as the smallest FPR at which TPR still reaches 90 %. Hold ipTM to
the same rule and the comparison becomes far more lopsided than anything in the manuscript:

| at TPR ≥ 90 % | threshold | TPR | **FPR** |
|---|---|---|---|
| VHH — ipTM | 0.108 | 90.65 % | **54.68 %** |
| VHH — AFilter | 0.517 | 97.12 % | **1.44 %** |
| VHVL — ipTM | 0.111 | 90.65 % | **79.44 %** |
| VHVL — AFilter | 0.611 | 92.52 % | **7.48 %** |

To retain 90 % of correct poses ipTM has to admit over half, and for antibodies four fifths, of
the incorrect ones. This is the strongest honest form of the paper's argument and it is currently
not made.

### 4. ipTM is complementary to the energy features, not superseded by them

The Discussion says AFilter *"sidesteps this limitation entirely"* and that confidence scores
*"cannot detect"* what the energies detect. The data says the two signals add. Twenty
**PDB-grouped** 70/30 splits (no complex in both halves), same Random Forest settings:

| features | median AUC — VHH | median AUC — VHVL |
|---|---|---|
| the 36 energy terms | 0.9657 | 0.9450 |
| ipTM alone | 0.8906 | 0.8561 |
| **36 energy terms + ipTM** | **0.9847** | **0.9626** |

Adding ipTM as a 37th feature gains a median **+0.0131** and **+0.0128** AUC, improving 15 of 20
and 18 of 20 splits. ipTM also tracks docking quality on its own — Spearman ρ = 0.683 and 0.678
against DockQ (n = 216 and 311, p < 1e-30). The honest framing is complementary signals, not an
orthogonal replacement; a combined filter is the obvious next model.

## A fifth thing, found while checking the above

The new archive makes the training/validation relationship explicit, and it is tighter than
`CONFOUND.md` reported.

`pt.py` splits the pool 80/20 (`random_state=42`, stratified) and writes `{vhh,vhvl}_train_set.csv`
(1,172 and 2,120 rows) and the 1:1-balanced validation sets (278 and 428). But `RandomForest.py`
does **not** read the train split. It reads `vhh.csv` / `vhvl.csv`, which are the **undivided
pool** — 1,465 and 2,620 rows, the same id sets as `pt.py`'s input. So:

* **278 of 278** and **428 of 428** validation rows are rows of the training matrix — the same
  conformations, not merely the same complexes. `CONFOUND.md`'s "58.5 % and 51.1 % of validation
  pairs also appear in training" is the complex-level understatement of this.
* For the two deployed models, the only validation rows actually held out are the 1 % holdout plus
  that model's own cross-validation fold: **48 of 278** and **86 of 428**. The other **230** and
  **342** were in its training set.

The inflation is real but modest, because `max_depth=5` limits memorisation:

| deployed model | rows it trained on | rows held out from it | all 278 / 428 (as published) |
|---|---|---|---|
| nanobody (seed 66011438, fold 2) | 98.26 % | **95.83 %** | 97.84 % |
| antibody (seed 92618952, fold 4) | 92.98 % | **90.70 %** | 92.52 % |

About **2 percentage points**. On the clean held-out rows only, with ipTM scored on exactly the
same rows, AFilter still wins clearly:

| held-out rows only | AFilter | ipTM @ 0.8 | Δ |
|---|---|---|---|
| VHH (n = 48) | 95.83 % acc, 96.43 % TPR | 79.17 % acc, 64.29 % TPR | +16.7 acc, +32.1 TPR |
| VHVL (n = 86) | 90.70 % acc, 90.24 % TPR | 81.40 % acc, 70.73 % TPR | +9.3 acc, +19.5 TPR |

The fix is one line in `RandomForest.py` — read `*_train_set.csv` instead of the pool — and it
would cost about two points of reported accuracy.

## Bottom line

The ipTM comparison is **real and reproduces exactly**, and the conclusion it supports — that
AF3's own interface confidence is not an adequate quality filter for antibody-antigen docking —
holds under every variant tested here, including the clean held-out subset and a tuned baseline.
Four statements around it need adjusting: the provenance of the scores, the "30–37 %" figure, the
"15–17 point" accuracy gap, and the claim that the energy features and ipTM are mutually
exclusive.
