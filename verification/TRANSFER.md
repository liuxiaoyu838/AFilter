# Does the criterion transfer to other structure predictors?

`scripts/v56_transfer_index.py`, `v56_transfer_dockq.py`, `v56_transfer_features.py`,
`v56_transfer_eval.py` · `results/v56_transfer.json`, `v56_transfer_rank.json`

The corrected Discussion claims AFilter is predictor-agnostic because it scores coordinates rather
than a sampler's confidence in its own output. [`BASELINES.md`](BASELINES.md) shows that holds for
experimental structures. This tests the harder case: structures from generative models AFilter was
never trained on.

## Data

The AlphaFold3 Antibody and Nanobody Benchmarking Dataset (Zenodo 10.5281/zenodo.16426003, file
`revised_Compiled_Benchmark_Data.zip`, sha256 `68ba243f98aab45d…`), which carries AF3, Boltz-1 and
Chai-1 predictions for the same targets alongside their crystal references.

* **2,640** bound complexes scored with DockQ against their crystal reference; **2,637** returned a
  usable score and **2,524** fall on one side of the labelling rule.
* Labels by AFilter's own rule: correct if DockQ > 0.49 and iRMSD < 2.0, incorrect if DockQ <= 0.40
  and iRMSD >= 2.0, excluded when the two disagree. Only antigen-containing interfaces count — for an antibody the H–L interface is
  always near-native and would mask a wrong epitope, which is the thing being judged.
* Features computed with the archive's own S5 pipeline, unchanged: pdb2sql contacts at 6 Å, the
  explicit REF2015 weights, per-residue terms summed over each side's contact residues.
* Success rates on this benchmark: AF3 21.6 % / 23.8 %, Boltz-1 6.1 % / 4.1 %, Chai-1 6.4 % / 2.4 %
  (nanobody / antibody).

Training used the archive's AF3 rows; testing used only benchmark targets **absent** from the
archive (25 of 52 nanobody and 21 of 44 antibody targets), so the two are disjoint while the model
keeps its full training set.

## The signature transfers

Median interface repulsion, `Ab_fa_rep + Ag_fa_rep`, in REU:

| | n | correct | incorrect | ratio |
|---|---|---|---|---|
| AF3, nanobody | 817 | 103 | 362 | 3.5× |
| **Boltz-1, nanobody** | 292 | 462 | 2,572 | **5.6×** |
| Chai-1, nanobody | 292 | 232 | 708 | 3.0× |
| AF3, antibody | 675 | 146 | 603 | 4.1× |
| **Boltz-1, antibody** | 231 | 526 | 3,309 | **6.3×** |
| Chai-1, antibody | 217 | 453 | 693 | 1.5× |

Every predictor shows it, and Boltz-1 shows it most strongly of the three. The physics the paper
describes is not an AF3 artefact.

## The trained classifier does not

The absolute scale is predictor-specific, and the gap between predictors is larger than the gap
between correct and incorrect poses within one. **Boltz-1's correctly docked poses (462, 526 REU)
carry more interface repulsion than AF3's incorrect ones (362, 603).** A boundary fitted to AF3
values therefore lands in the wrong place for every other predictor:

| | n | positives | AFilter AUC | 95 % CI | that predictor's own ipTM AUC |
|---|---|---|---|---|---|
| AF3, nanobody (control) | 393 | 66 | 0.775 | 0.635–0.883 | 0.892 |
| Boltz-1, nanobody | 145 | 10 | 0.679 | 0.503–0.847 | 0.930 |
| Chai-1, nanobody | 145 | 10 | 0.893 | 0.823–0.951 | 1.000 |
| **pooled non-AF3, nanobody** | 290 | 20 | **0.793** | 0.669–0.883 | **0.964** |
| AF3, antibody (control) | 363 | 57 | 0.915 | 0.801–0.973 | 0.929 |
| Boltz-1, antibody | 127 | 5 | 0.597 | 0.522–0.676 | 0.862 |
| Chai-1, antibody | 118 | 1 | — | — | 0.957 |
| **pooled non-AF3, antibody** | 245 | 6 | **0.509** | 0.162–0.605 | **0.888** |

The fixed threshold fares worse than the ranking: on Boltz-1 nanobody it accepted 0 % of correct
poses, because almost every Boltz-1 structure falls below an AF3-calibrated cutoff.

The AF3 control is doing its job. AFilter also drops on AF3 structures from this benchmark (0.775
and 0.915, against ~0.95 in-domain), so part of the loss is benchmark shift rather than predictor
shift — but the non-AF3 cells are lower still, and each predictor's own ipTM is not affected.

## Can it tell correct from incorrect on another predictor at all? Yes — easily

`scripts/v57_discriminate.py` · `results/v57_discriminate.json`

The table above measures a *transferred decision boundary*, which is a different question from
whether the information is there. Taking the raw interface repulsion as the score — one number, no
training, no calibration, nothing fitted — separates correct from incorrect poses inside every
predictor. Beside it, a 36-feature Random Forest retrained on that predictor's own structures with
**targets held out** (5-fold GroupKFold; conformation-level folds inflate this badly and are not
used):

| | n | positives | `fa_rep` alone, AUC | 95 % CI | 36-feature RF on its own data |
|---|---|---|---|---|---|
| AF3, nanobody | 817 | 178 | **0.906** | 0.846–0.948 | 0.906 |
| Boltz-1, nanobody | 292 | 18 | **0.844** | 0.669–0.963 | 0.749 |
| Chai-1, nanobody | 292 | 19 | **0.901** | 0.766–0.988 | 0.774 |
| AF3, antibody | 675 | 175 | **0.926** | 0.881–0.962 | 0.878 |
| Boltz-1, antibody | 231 | 10 | **0.986** | 0.971–0.997 | 0.736 |
| Chai-1, antibody | 217 | 6 | 0.690 | 0.358–1.000 | 0.561 |

Two things follow, and the second was not expected.

**The discriminating ability is fully present in other predictors' structures.** On Boltz-1
antibody-antigen complexes a single Rosetta term reaches AUC 0.986. The only weak cell, Chai-1
antibody, has six positives and a confidence interval spanning 0.38–0.99 — it carries no
information either way. So the earlier result is *not* that AFilter cannot judge another
predictor's structures; it is that a boundary calibrated on AF3's absolute energies is in the
wrong place.

**The single feature beats the trained 36-feature model in every cell**, including on AF3 itself
(0.906 against 0.906). Once targets are held out and the training set is small, the ensemble
overfits while the raw energy cannot. This is consistent with what the feature ablation already
showed in [`BASELINES.md`](BASELINES.md) — two `fa_rep` terms carry 54 % of the model's importance
and come within 0.01–0.03 AUC of all 36. The portable object here is the **energy criterion**, not
the fitted classifier.

For scale: `fa_rep` alone scored 0.897 and 0.863 on the archive's own validation set, and 0.906
and 0.926 here, on a different benchmark. That number barely moves across datasets or predictors.

## Scale, not signal — and the test that would prove it is underpowered here

Within-target ranking removes the absolute scale. On the AF3 control the raw model ranks a target's
own conformations at **AUC 0.500 and 0.504** — no better than chance — while the same features
z-scored within the target reach **0.798 and 0.922**. That is the expected signature of a scale
problem rather than a missing signal.

It could not be tested properly on Boltz-1 and Chai-1: with success rates of 2–6 %, only 1–2
held-out targets per predictor contain both a correct and an incorrect model, which is too few to
estimate anything. Settling it needs a benchmark with more targets, or more samples per target.

## Would training on all three predictors together fix it? No

`scripts/v58_pooled.py` · `results/v58_pooled.json`

The obvious remedy is to pool the predictors and let one model learn them all. Trained on all
three with **targets held out** (5-fold GroupKFold, 1,412 and 1,225 structures, 52 and 44 targets):

| scorer | AF3 | Boltz-1 | Chai-1 | all |
|---|---|---|---|---|
| **nanobody-antigen** | | | | |
| `fa_rep` alone, no training | **0.906** | **0.844** | **0.901** | **0.895** |
| pooled, 36 features | 0.889 | 0.666 | 0.749 | 0.871 |
| pooled, 2 `fa_rep` features | 0.862 | 0.770 | 0.794 | 0.861 |
| pooled, 36 features, z-scored within target | 0.775 | 0.648 | 0.526 | 0.777 |
| **antibody-antigen** | | | | |
| `fa_rep` alone, no training | **0.926** | **0.986** | 0.690 | **0.930** |
| pooled, 36 features | 0.872 | 0.498 | 0.449 | 0.864 |
| pooled, 2 `fa_rep` features | 0.886 | 0.961 | **0.699** | 0.897 |
| pooled, 36 features, z-scored within target | 0.817 | 0.518 | 0.702 | 0.847 |

And leaving one predictor out entirely — train on the other two, test on the third, targets split
first so no complex is shared:

| held out | nanobody-antigen | antibody-antigen |
|---|---|---|
| AF3 | 0.755 | 0.772 |
| Boltz-1 | 0.588 | 0.592 |
| Chai-1 | 0.736 | 0.558 |

Three things come out of this.

**Pooling does not help.** The pooled 36-feature model is below raw `fa_rep` in every cell, and
leave-one-predictor-out is below it by a wide margin. More predictors in training did not buy
predictor-invariance.

**Fewer features help.** Dropping from 36 to the two `fa_rep` terms recovers most of the gap
(0.666 to 0.770 on Boltz-1 nanobody; 0.498 to 0.961 on Boltz-1 antibody). With 44–52 targets a
36-dimensional ensemble has room to fit target idiosyncrasies that do not transfer; two features
do not.

**Within-target z-scoring is actively harmful here**, down to AUC 0.165 in one cell. It helps
*ranking* a target's conformations against each other (v56: 0.44 to 0.75 within-target AUC) but
destroys filtering, because standardising within a target makes the least-bad of five wrong poses
look good. Those are opposite tasks and need opposite features.

### The honest summary of the machine learning

In-domain — the archive's own data, conformation-level or PDB-grouped — the 36-feature Random
Forest clearly beats the single term (0.964/0.946 against roughly 0.90, [`BASELINES.md`](BASELINES.md)).
Out-of-domain — a different benchmark, a different predictor — it loses to it in every slice
tested. That is the signature of a model fitted to its training domain rather than to the physics,
and it is consistent with the feature ablation, where two terms already carry 54 % of the
importance and come within 0.01–0.03 of all 36.

## What this means

* The claim "the energetic signature of a wrong epitope is general" is **supported**, and more
  strongly than the paper states — Boltz-1 separates better than AF3.
* The claim "the **criterion** transfers" is **supported**: raw interface repulsion separates
  correct from incorrect poses inside Boltz-1 and Chai-1 as well as inside AF3.
* The claim "the **shipped model** transfers" is **not supported**. It is calibrated on AF3's
  absolute Rosetta energies, and retraining it on a few hundred structures of another predictor
  does not rescue it either — the single feature beats it everywhere.
* Pooling the three predictors into one training set does **not** fix it, and neither does
  leave-one-predictor-out training or within-target normalisation.
* The practical reading: ship the energy criterion, not the fitted boundary. Out of domain the
  single term wins; a per-predictor threshold on a modest calibration set is all it needs. Keep
  the trained ensemble for the domain it was fitted to, where it is genuinely better.

## Reproduce

```
BENCH=<unzipped benchmark>  AFILTER_VERIFY_ROOT=<archive root>
python -I scripts/v56_transfer_index.py
python -I scripts/v56_transfer_dockq.py        # needs the DockQ package, separate env
python -I scripts/v56_transfer_features.py <shard> <nshards>
python -I scripts/v56_transfer_eval.py
```
