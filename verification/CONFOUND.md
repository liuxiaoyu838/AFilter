# The experimental-structure confound, measured

`verification/scripts/v43_confound.py` · results in `verification/results/v43_confound.json`

## The problem

The positive class in training and validation is not one thing. It combines **correctly docked
AF3 predictions** with **experimentally determined structures**, while every negative is an AF3
model:

| | nanobody-antigen | antibody-antigen |
|---|---|---|
| experimental rows in the matrix | 339 | 892 |
| correctly docked AF3 rows | 430 | 685 |
| share of validation positives that are experimental | 44.6 % | 54.7 % |
| share of validation negatives that are experimental | 0 % | 0 % |

A classifier can score well on that split by learning the difference between a crystal structure
and a predicted one, which is not the task the paper claims. Two further properties push the same
way: the split is over individual **conformations** rather than complexes, so 58.5 % and 51.1 %
of validation pairs also appear in training; and the reported figures are the best of 102,500 and
80,000 evaluations on that same validation set.

The conformation-level overlap is in fact total, not partial: `RandomForest.py` reads the
undivided pool (`vhh.csv`, `vhvl.csv`) rather than `pt.py`'s train split, so **278 of 278** and
**428 of 428** validation rows are rows of the training matrix. For the deployed models only 48
and 86 of them were held out, where accuracy is 95.83 % and 90.70 % rather than 97.84 % and
92.52 %. See [`IPTM.md`](IPTM.md).

## (a) How separable are the two kinds of positive?

Train a Random Forest on the same 36 features to tell experimental structures from correctly
docked AF3 models, nothing else. Ten 70/30 stratified splits.

| | median AUC |
|---|---|
| nanobody-antigen | **0.995** |
| antibody-antigen | **0.996** |

They are almost perfectly separable. So the published positive class carries a signal that has
nothing to do with docking quality, and part of the reported discrimination is that signal.

## (b) What happens when the confound is removed

Same model, same hyper-parameters, same threshold rule (smallest FPR at which TPR still reaches
90 %), 10 outer splits × 20 seeds = 200 models per condition, validation balanced 1:1 in both.

* **published** - all rows, split over conformations, positives mixed, as the paper does it;
* **AF3 only, grouped** - experimental rows dropped, split by `GroupShuffleSplit` on the PDB
  entry so no complex appears on both sides.

### nanobody-antigen

| | accuracy | TPR | FPR | AUC |
|---|---|---|---|---|
| published | **94.96** (94.24-95.68) | 91.37 | 1.44 | 0.99 |
| AF3 only, grouped | **81.77** (75.58-87.78) | 89.58 | 26.13 | 0.93 |

### antibody-antigen

| | accuracy | TPR | FPR | AUC |
|---|---|---|---|---|
| published | **91.63** (90.49-92.34) | 90.43 | 7.18 | 0.97 |
| AF3 only, grouped | **84.47** (81.27-86.74) | 89.82 | 21.38 | 0.91 |

Medians with the interquartile range over the 200 models.

## What this means

Removing both the confound and the conformation-level split costs **13.2 points of accuracy for
nanobodies and 7.2 for antibodies**, and the AUC falls from 0.99 to 0.93 and from 0.97 to 0.91.
Almost all of the loss is in the false positive rate, which rises from 1.4 % to 26 % and from
7.2 % to 21 % at a fixed 90 % true positive rate. The method still works - an AUC of 0.91-0.93 on
a grouped, prediction-only split is a real filter - but it is a weaker filter than the validation
numbers imply.

This also accounts for a gap the paper leaves unexplained. The independent June-November 2025 test
set contains only AF3 predictions and no complex seen in training, so it is free of both problems,
and AFilter scores 91.7 % and 87.2 % there against 97.8 % and 92.5 % on the archived validation
split. That drop is what the confound predicts.

## What to do about it

Nothing here requires new data. The deposited tables support a grouped, prediction-only
re-evaluation directly: filter `pdb_id` on the `_AlphaFold3_` tag and split on the four-character
accession. Reporting that number beside the validation number, rather than instead of it, would
make the claim defensible without weakening it: the external test set already shows the method
generalising.
