# Why k-nearest neighbours is not in the algorithm comparison

`scripts/v46_knn.py` · `results/v46_knn.json`

## The question

The archived Prism tables behind Figure 3C (`data/figure_source/Fig2_MLs_AUC_for_*.csv`)
carry **six** columns, not the five the published panel plots. The sixth is a
k-nearest-neighbours classifier, and on the published conformation-level split it scores at
or near the top:

| | KNN | best reported algorithm |
|---|---|---|
| VHH-Ag  | 0.9523 | Random Forest 0.9497 |
| VHVL-Ag | 0.9695 | AdaBoost 0.9447 |

So either the panel omits the winner, or KNN's number does not mean what the other five
numbers mean. It is the second.

## Why KNN does not measure the same thing

Every other algorithm in the comparison fits a rule over the 36 Rosetta energy terms: a
decision boundary that says which combinations of interface energies indicate a correct
pose. KNN fits nothing. It is an instance-based learner — at prediction time it looks up the
most similar rows in the training table and copies their labels. Its score answers "is a
structure like this one already in the training set?", not "do the energy terms separate
correct poses from incorrect ones?".

That distinction is normally harmless. It is not harmless here, because **each PDB entry
contributes several AF3 conformations**, and sibling conformations of one complex have very
similar interface energies. Under a conformation-level split the siblings are divided
between training and validation, so a validation row's nearest training neighbour is
routinely another conformation of the same complex:

| | rows | PDB entries | nearest training neighbour is a same-entry sibling |
|---|---|---|---|
| VHH  | 1,465 | 348 | **65.5 %** |
| VHVL | 2,620 | 897 | **54.0 %** |

KNN is therefore rewarded for near-duplicate retrieval. The reported AUC is a measure of how
densely the training set covers each complex, not of a learned energetic regularity.

## The test

Re-run all six algorithms twice over the same feature matrix: once with the published
conformation-level split, once with a `GroupShuffleSplit` grouped by PDB entry, so that no
complex appears on both sides. 10 outer splits each; mean AUC ± SD.

### VHH-Ag

| algorithm | conformation-level | PDB-grouped | change |
|---|---|---|---|
| **KNN** | 0.9723 ± 0.0068 | 0.8523 ± 0.0398 | **−0.120** |
| Random Forest | 0.9845 ± 0.0059 | 0.9695 ± 0.0196 | −0.015 |
| GBDT | 0.9867 ± 0.0048 | 0.9583 ± 0.0177 | −0.028 |
| AdaBoost | 0.9814 ± 0.0056 | 0.9506 ± 0.0209 | −0.031 |
| Decision Tree | 0.9196 ± 0.0116 | 0.8259 ± 0.0215 | −0.094 |
| Naive Bayes | 0.8889 ± 0.0209 | 0.8295 ± 0.0669 | −0.059 |

### VHVL-Ag

| algorithm | conformation-level | PDB-grouped | change |
|---|---|---|---|
| **KNN** | 0.9677 ± 0.0043 | 0.8160 ± 0.0428 | **−0.152** |
| Random Forest | 0.9691 ± 0.0068 | 0.9496 ± 0.0186 | −0.020 |
| GBDT | 0.9802 ± 0.0046 | 0.9467 ± 0.0228 | −0.034 |
| AdaBoost | 0.9654 ± 0.0066 | 0.9216 ± 0.0213 | −0.044 |
| Decision Tree | 0.8929 ± 0.0146 | 0.8389 ± 0.0306 | −0.054 |
| Naive Bayes | 0.9008 ± 0.0153 | 0.8817 ± 0.0478 | −0.019 |

KNN's rank on VHVL-Ag goes from **3rd of 6** to **last of 6**. Its loss is three to eight
times that of any ensemble method. Random Forest, the deployed model, loses 0.015–0.020 —
it is generalising an energy rule, and the rule survives when the complex is unseen.

## Conclusion

KNN is excluded from the Figure 3C comparison and from the reported algorithm selection. The
published panel's five-algorithm composition is therefore correct; what was missing from the
manuscript was the statement of *why*.

That statement now ships with the paper: the corrected Methods section gives it in brief and
points to **Supplementary Note S1**, which carries the full argument, Table S1 (nearest-neighbour
composition), Table S2 (both splits, all six algorithms) and Figure S1. The supplementary document
is `AFilter_20260816_BioRxiv_Supplementary.docx`; its figure is drawn by `scripts/v47_figS1.py`
from `results/v46_knn.json`.

Two caveats worth keeping in view, neither of which changes the exclusion:

- The Decision Tree also loses heavily on VHH (−0.094). A single unpruned tree memorises in
  much the same way. It stays in the panel because the authors reported it, and because it
  is the one algorithm whose poor showing the paper already uses to argue for ensembles.
- The grouped-split column is a *diagnostic* here, not a restatement of AFilter's
  performance. The headline validation figures and their own confounds are treated in
  [CONFOUND.md](CONFOUND.md).

## Reproduce

```
AFILTER_VERIFY_ROOT=<archive root> python -I scripts/v46_knn.py
```

Writes `results/v46_knn.json`. Requires scikit-learn 1.0.2 / numpy 1.26.4 (see
[REPRODUCTION.md](REPRODUCTION.md)).
