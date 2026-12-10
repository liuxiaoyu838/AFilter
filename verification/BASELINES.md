# The headline comparison, re-run on equal terms

`scripts/v53_headline.py` · `results/v53_headline.json`

The manuscript's central quantitative claim is that AFilter improves on ipTM-based filtering:
**97.8 % vs 82.7 %** for nanobodies and **92.5 % vs 79.4 %** for antibodies. Both numbers in each
pair reproduce exactly from the archive ([`IPTM.md`](IPTM.md)). The comparison between them does
not survive being made on equal terms.

## Why the published comparison is not like-for-like

Three asymmetries, all in the same direction:

1. **The evaluation set counts experimental structures as positives.** 44.6 % (VHH) and 54.7 %
   (VHVL) of validation positives are SAbDab/RCSB crystal structures; every negative is an AF3
   model. ipTM is a prediction-confidence score and was never meant to score a crystal structure,
   so those rows penalise it. Removing them lifts ipTM's AUC from 0.891 to 0.960 (VHH) and from
   0.836 to 0.925 (VHVL) without touching AFilter.
2. **The deployed AFilter model was trained on the rows it is scored on** ([`CONFOUND.md`](CONFOUND.md)),
   while ipTM is training-free.
3. **ipTM is pinned to a fixed 0.8 cutoff** while AFilter's threshold is tuned on the data.

## Which of the three actually causes the margin

`scripts/v54_gap.py` varies one factor at a time from the published corner, every cell scored on
the same PDB-grouped test splits (40 splits, medians, accuracy at the TPR >= 0.90 rule for every
trained scorer).

| | VHH AFilter | VHH ipTM | VHH gap | VHVL AFilter | VHVL ipTM | VHVL gap |
|---|---|---|---|---|---|---|
| published corner | 97.24 | 83.02 | **+14.22** | 91.89 | 80.51 | **+11.38** |
| change **T** only: ipTM gets the same TPR >= 0.90 rule | 97.24 | 69.53 | +27.71 | 91.89 | 56.96 | +34.93 |
| change **E** only: AF3 predictions only, ipTM back at 0.8 | 96.27 | 89.64 | **+6.63** | 88.62 | 88.49 | **+0.13** |
| change **L** only: AFilter retrained, entries held out | 91.86 | 83.02 | +8.84 | 90.10 | 80.51 | +9.59 |
| all three | 87.90 | 94.48 | **−6.58** | 81.36 | 89.06 | **−7.70** |

**The evaluation set is the cause, not the threshold.**

* **E, the experimental positives, is the dominant factor.** Removing them alone takes the gap
  from +14.22 to +6.63 on VHH (7.6 points of the margin) and from +11.38 to +0.13 on VHVL —
  on antibodies it accounts for essentially the whole published margin by itself. This says where the
  number comes from, not that the capability behind it is fake — see *The crystal-structure result
  is a real capability* below, which shows the capability is genuine and transferable. The two
  findings are compatible: the ability is real, and it is not the ability the headline claims to
  measure.
* **L, the training leakage, is second**: 5.4 points on VHH, 1.8 on VHVL.
* **T, the 0.8 cutoff, works the other way.** Giving ipTM a matched TPR >= 0.90 rule on the
  published evaluation set makes it *worse*, not better (83.02 to 69.53, 80.51 to 56.96), so the
  fixed 0.8 was if anything generous to ipTM there. The reason is mechanical: reaching 90 % recall
  on a set where half the positives are crystal structures forces the threshold so low that
  specificity collapses.

The mechanism is measurable directly. At the 0.8 cutoff ipTM recovers

| | experimental positives | AF3 positives |
|---|---|---|
| VHH | **59.7 %** (n=62) | 77.9 % (n=77) |
| VHVL | **60.7 %** (n=117) | 66.0 % (n=97) |

AF3's confidence head is scoring crystal structures it did not generate, and under-scores them.
Those rows are labelled positive, so every confidence score is penalised for them while AFilter —
trained on those same rows — learns to call them positive.

One caveat on reading the table: accuracy is base-rate dependent, and removing the experimental
positives also changes the class balance (VHVL goes from 214 positives / 214 negatives to 97 / 214),
so part of ipTM's rise in the **E** row is a base-rate effect rather than signal. The AUC
comparison in the next section is free of that and gives the same answer.

## The comparison on equal terms

AF3 predictions only, both scored on the same rows, AFilter retrained for every split on all
training rows whose PDB entry is absent from the test set (so it keeps its full training set and
still never sees the entries it scores), both given the same TPR >= 0.90 operating rule. 40 splits,
medians.

### VHH-Ag — 216 rows, 72 PDB entries, ~1,118 training rows per split

| scorer | AUC | accuracy | TPR | FPR |
|---|---|---|---|---|
| AFilter, as deployed (saw these rows) | 0.9885 | 95.42 | 91.11 | 2.22 |
| AFilter, retrained, entries held out | 0.9546 | 85.17 | 89.38 | 15.73 |
| AFilter, retrained without experimental positives | 0.9589 | 87.84 | 88.89 | 12.27 |
| **ipTM** | **0.9758** | **94.42** | 91.83 | **4.31** |
| AFilter + ipTM | 0.9767 | 90.65 | 88.68 | 8.60 |
| ipTM at the paper's fixed 0.8 | — | 89.35 | 77.92 | 4.32 |

### VHVL-Ag — 311 rows, 114 PDB entries, ~2,078 training rows per split

| scorer | AUC | accuracy | TPR | FPR |
|---|---|---|---|---|
| AFilter, as deployed (saw these rows) | 0.9537 | 87.22 | 88.57 | 14.04 |
| AFilter, retrained, entries held out | 0.9011 | 79.01 | 88.60 | 25.62 |
| AFilter, retrained without experimental positives | 0.9098 | 81.75 | 88.57 | 22.41 |
| **ipTM** | **0.9384** | **87.78** | 88.64 | **12.65** |
| AFilter + ipTM | 0.9263 | 84.66 | 88.64 | 17.16 |
| ipTM at the paper's fixed 0.8 | — | 86.50 | 65.98 | 4.21 |

**On equal terms ipTM is the better scorer in both modalities**, and combining the two does not
beat ipTM alone. Training AFilter without the experimental positives helps it slightly
(+0.004 and +0.009 AUC), which is consistent with those rows being a confound rather than signal.

This does not say AFilter is worthless — at the paper's own fixed 0.8 cutoff ipTM recovers only
77.9 % and 66.0 % of correct predictions, which is the weakness the paper set out to address, and
AFilter holds TPR near 90 % by construction. It says the *margin* the paper reports is an artefact
of the evaluation design, and that the honest claim is much narrower.

## Every AF3 confidence, on both protocols

The confidence scores need no training, so they can be read off directly. What changes between
the two protocols is the evaluation set, and it changes them a lot.

### Under the published protocol — all validation rows, experimental structures counted as positives

| score | VHH AUC | VHVL AUC |
|---|---|---|
| ipTM (max antibody-antigen chain pair) | 0.8914 | 0.8363 |
| ipTM (mean antibody-antigen chain pair) | 0.8916 | 0.8418 |
| ipTM (global) | 0.8891 | 0.8127 |
| pTM | 0.8848 | 0.8073 |
| ranking_score | 0.8831 | 0.7973 |
| fraction_disordered | 0.5779 | 0.5747 |
| has_clash | 0.5000 | 0.5000 |
| AFilter (deployed; trained on these rows) | 0.9924 | 0.9733 |

On this protocol AFilter beats every confidence AF3 emits. **That statement should not be made**,
because the protocol is the one this report is about: the experimental positives depress every
confidence score, and the AFilter column comes from a model that saw the rows.

### On equal terms — AF3 predictions only, same rows, same PDB-grouped splits

| score | VHH AUC | VHVL AUC |
|---|---|---|
| **ipTM (max antibody-antigen chain pair)** | **0.9758** | 0.9384 |
| **ipTM (mean antibody-antigen chain pair)** | **0.9758** | **0.9499** |
| ipTM (global) | 0.9747 | 0.8536 |
| ranking_score | 0.9671 | 0.8465 |
| pTM | 0.9379 | 0.8430 |
| fraction_disordered | 0.5484 | 0.4532 |
| has_clash | 0.5000 | 0.5000 |
| AFilter, retrained, entries held out | 0.9546 | 0.9011 |
| AFilter, retrained without experimental positives | 0.9589 | 0.9098 |

Removing the experimental positives lifts *every* confidence score, not only ipTM — ranking_score
goes 0.883 to 0.967 on VHH. Against a properly held-out AFilter the honest ordering is:

* AFilter **loses** to the antibody-antigen chain-pair ipTM in both modalities;
* AFilter **beats** pTM in both, and beats global ipTM and ranking_score on VHVL;
* on VHH, ranking_score (0.9671) also edges out AFilter (0.9546-0.9589).

So the defensible claim is narrow: *AFilter is better than AF3's global confidences (pTM,
ranking_score) but not better than the chain-pair ipTM that is the right baseline for this task.*

One observation survives both protocols and does not involve AFilter at all: **AF3's own
`has_clash` flag has AUC exactly 0.500** — it never fires on a discriminating case — while the
Rosetta repulsive term is the top feature by a wide margin. The steric signal is real and AF3
does not expose it; that is a statement about AF3, and it stands however the comparison is framed.

## The crystal-structure result is a real capability, not memorisation

`scripts/v55_transfer.py` · `results/v55_transfer.json`

AFilter accepts experimental structures that ipTM rejects. That could mean two different things:
its energy judgement genuinely transfers to coordinates from any source, or it was trained on
experimental structures and learned their signature. Those have opposite implications, so they
have to be separated.

Train on **AF3 predictions only** — correct vs incorrect poses, never showing the model an
experimental structure — fix the threshold on held-out AF3 rows as deployment would, then ask what
it does with crystal structures it has never seen. PDB entries disjoint throughout, 40 splits.

| | VHH | VHVL |
|---|---|---|
| accepts **unseen** crystal structures | **92.9 %** | **95.3 %** |
| accepts correct AF3 poses | 93.4 % | 88.5 % |
| accepts incorrect AF3 poses | 22.7 % | 21.7 % |
| ipTM accepts crystal structures at 0.8 | 59.7 % | 60.7 % |

**The judgement transfers.** A model that has never seen a crystal structure accepts them at the
same rate as it accepts correct AF3 poses, while still rejecting ~78 % of incorrect ones. This is
not provenance detection — provenance detection is separately possible (crystal vs correct-AF3 is
separable at AUC 0.96–0.98 if you train for it), but AFilter does not need it.

The architectural reason is real: an energy function scores coordinates, so it applies to any
structure; a confidence head scores its own sampling, so it has nothing to say about a structure
it did not generate. ipTM's 60 % is not a tuning failure, it is a category limit.

Two qualifications keep this honest:

* Accepting a crystal structure is an **easier test** than separating correct from incorrect AF3
  poses. Experimental coordinates are refined against density and carry little repulsive strain,
  so a sane energy criterion should accept them. The result shows the criterion is sane and
  portable; it does not show epitope discrimination.
* It does not rescue the published number. Transfer to experimental structures and accuracy at
  filtering AF3 output are different tasks; on the second one, measured on AF3 rows with entries
  held out, ipTM is still ahead (AUC 0.938/0.950 against 0.901/0.910). Both statements are true at
  once.

The practical consequence runs the other way from "remove the confound": this is a **better claim
than the one the paper makes**, and mixing those rows into the headline accuracy wastes it. Run it
as its own experiment — AF3-only training, experimental structures as a held-out transfer set —
and the claim becomes *AFilter is predictor-agnostic where ipTM is not*, which is demonstrated,
architecturally motivated, and extends directly to other predictors.

## Interface size is not the confound it might have been

The 36 features are sums over interface contact residues, so they could be a proxy for interface
size. Residue counts are recoverable exactly from the archived per-term tables (`total / avg`).
Median interface: 64 residues (VHH), 71 (VHVL). PDB-grouped AUC:

| features | VHH | VHVL |
|---|---|---|
| interface residue count alone | 0.4943 | 0.5456 |
| the 36 sums (as published) | 0.9638 | 0.9458 |
| the 36 divided by interface size | 0.9658 | 0.9470 |
| per-residue + size as its own feature | 0.9670 | 0.9499 |

Interface size alone is at chance, and normalising by it changes nothing. **This objection is
dead** — the sums are not a size proxy, and the published feature definition needs no change.

## How much do the other 34 features buy?

PDB-grouped AUC:

| features | VHH | VHVL |
|---|---|---|
| `Ab_fa_rep` + `Ag_fa_rep` only | 0.9305 | 0.9347 |
| top 10 by importance | 0.9669 | 0.9463 |
| all 36 | 0.9638 | 0.9458 |

Two features reach within 0.03 and 0.01 of all 36, and the top 10 match all 36. The paper's own
top-10 selection is justified; the "36-dimensional" framing oversells what the model uses.

## The independent test set cannot separate 87 % from 97 %

Complex-level bootstrap, 2,000 resamples over the 12 + 12 complexes of Figure 4B:

| | point | 95 % CI |
|---|---|---|
| nanobody-antigen | 91.7 % | 83.3 - 98.3 % |
| antibody-antigen | 87.2 % | 76.1 - 96.1 % |

Twelve complexes per modality is too few to support a two-significant-figure claim.
