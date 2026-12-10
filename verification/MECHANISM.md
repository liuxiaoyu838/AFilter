# What the interface-energy signal is a property of

`verification/scripts/v67_sidechain.py`, `v68_native_energy.py`, `v69_clash_anatomy.py`,
`v70_clash_vs_hasclash.py`, `v71_rotamer_vs_clash.py`, `v72_repack_only.py`,
`v73_relax_controlled.py` · results in the matching `*.json` under `verification/results/`

The manuscript shows unrelaxed interface energy separates correct from incorrect AF3
antibody–antigen poses. It does not say what the energy is measuring. An external steric read
could be reporting either of two very different things:

* **packing quality** — the backbones were placed well but the rotamers were chosen badly, in
  which case the signal is a cosmetic artifact of the generator's side-chain head and should
  vanish under any decent repacking; or
* **backbone placement** — through the strain an impossible placement necessarily creates.

These have opposite implications for how much the criterion is worth, and they are
distinguishable: hold the backbone fixed and let a rotamer optimiser try everything. Sections 3
and 4 do that. The answer is the second.

## 1. Wrong poses are not loosely docked — they are jammed

One pipeline (strip H → `pose_from_pdb` → explicit REF2015 weights → mean per-residue term over
the 6 Å contact residues), applied to the 24 external-test targets' AF3 samples **and** to each
target's deposited experimental structure. 368 structures, 0 errors.

| | n | `fa_rep` Ab | `fa_rep` Ag | sum | `fa_atr` Ab |
|---|---|---|---|---|---|
| vhh experimental | 12 | 1.82 | 1.50 | 3.43 | −6.09 |
| vhh AF3 correct | 40 | 2.69 | 2.36 | 4.90 | −5.87 |
| vhh AF3 wrong | 137 | 13.96 | 9.79 | 24.43 | −6.10 |
| vhvl experimental | 11 | 2.00 | 1.68 | 3.74 | −6.59 |
| vhvl AF3 correct | 105 | 3.60 | 2.89 | 6.56 | −6.49 |
| vhvl AF3 wrong | 60 | 11.46 | 10.84 | 23.15 | −6.40 |

`fa_atr` is flat to within 0.25 REU across all six rows — wrong poses bury as much interface as
correct ones. The separation is purely repulsive: wrong over correct 4.99× (vhh) and 3.53× (vhvl), wrong over experimental 7.12× and 6.19×. Per-target paired excess of correct
predictions over their own crystal structure: **+0.96 REU** (4 vhh targets), **+1.98 REU**
(7 vhvl targets).

Crystal structures are **not** at zero repulsion under this protocol, so the contrast was never
clash versus no clash. The correct-vs-wrong margin (~+10 REU) is ten times the
correct-vs-crystal margin.

## 2. The excess is a physically impossible overlap

Inter-chain heavy-atom pairs with r_i + r_j − d > cutoff (Bondi radii), classified backbone
(N, CA, C, O, OXT) vs side chain.

External test set, median per structure:

| | n | pairs > 0.4 Å | pairs > 0.8 Å | worst (Å) | % with any > 0.8 Å |
|---|---|---|---|---|---|
| vhh experimental | 12 | 1 | 0 | 0.43 | 0.0 |
| vhh AF3 correct | 40 | 3 | 0 | 0.61 | 35.0 |
| vhh AF3 wrong | 137 | 10 | 2 | 1.07 | 80.3 |
| vhvl experimental | 11 | 1 | 0 | 0.42 | 0.0 |
| vhvl AF3 correct | 105 | 6 | 0 | 0.73 | 33.3 |
| vhvl AF3 wrong | 60 | 11 | 2 | 1.02 | 83.3 |

Repeated on the 706-structure validation set (179 experimental, 527 AF3), where the experimental
baseline is large enough to calibrate the threshold:

| | n | worst median (Å) | worst max (Å) | % > 0.8 Å | % > 1.2 Å |
|---|---|---|---|---|---|
| vhh experimental | 62 | 0.46 | 1.14 | 6.5 | **0.0** |
| vhh AF3 correct | 77 | 0.56 | 1.33 | 11.7 | 1.3 |
| vhh AF3 wrong | 139 | 0.95 | 2.17 | 68.3 | **22.3** |
| vhvl experimental | 117 | 0.49 | 1.07 | 6.8 | **0.0** |
| vhvl AF3 correct | 97 | 0.71 | 1.61 | 30.9 | 6.2 |
| vhvl AF3 wrong | 214 | 1.11 | 2.89 | 86.0 | **38.3** |

0.8 Å is not the boundary — ~7 % of experimental structures cross it. **1.2 Å is**: 0 of 179
experimental structures, 22.3 % and 38.3 % of wrong predictions, worst cases 2.17 Å and 2.89 Å.
(That threshold was read off these same 179 structures, so it is a separability demonstration,
not an independently validated cutoff.)

Composition: of the severe (> 0.8 Å) pairs in wrong poses, **only 5.7 % (vhh) and 3.0 % (vhvl)
are backbone-against-backbone**; the side-chain share is 95.1 % and 97.3 % on the validation set.
Carried by TRP (113), TYR (94), ARG (79) on the vhh paratope and TYR (85) on the vhvl paratope;
TYR, PHE, ASP, GLU, ARG on the epitope side.

That composition invites the "bad rotamers" reading. Sections 3 and 4 show it is wrong.

**Not a substitute for the classifier.** Used alone as a score on the 706 rows, worst overlap
gives AUC 0.870/0.828 and the count beyond 0.8 Å gives 0.806/0.852, against ipTM's 0.960/0.925.
The clash is the mechanism; the 36-term decomposition is what performs.

## 3. The clash does not follow the rotamer

For every true-interface residue (interface defined on the experimental structure, mapped onto
the prediction by chain identity and global sequence alignment), two independent bits: is its χ1
crystallographic (|Δχ1| ≤ 40°), and does any of its atoms sit in an inter-chain overlap > 0.8 Å.

**P(residue sits in an overlap > 0.8 Å)**

| | χ1 correct | χ1 wrong | ratio |
|---|---|---|---|
| vhh, correct pose | 1.22 % (n = 1 723) | 4.20 % (n = 357) | 3.44× |
| vhh, wrong pose | 3.54 % (n = 5 672) | 3.94 % (n = 1 524) | **1.11×** |
| vhvl, correct pose | 1.01 % (n = 5 634) | 1.06 % (n = 1 131) | 1.05× |
| vhvl, wrong pose | 3.04 % (n = 3 319) | 2.68 % (n = 971) | **0.88×** |

Inside a wrong pose, rotamer correctness makes essentially no difference (1.11×, 0.88×). What
matters is the pose: **conditioning on the rotamer being exactly crystallographic, clash
probability is still 2.9× and 3.0× higher in a wrong pose** (3.54 % vs 1.22 %; 3.04 % vs 1.01 %).
A residue placed in precisely the right rotamer still interpenetrates its partner, three times as
often, because the backbone under it is misplaced.

(In correct poses the rotamer *does* matter for vhh — 1.22 % → 4.20 %, 3.44× — so a wrong rotamer
at a correct epitope is not always harmless. It is for vhvl, 1.05×. The pose-conditioned contrast
holds in both.)

Absolute rates are a few percent because most interface residues do not clash at all; the ratios
carry the finding, and residues are pooled across samples of the same target.

## 4. No rotamer assignment repairs a wrong backbone

Every side chain repacked with the backbone held completely fixed — `RestrictToRepacking` through
`PackRotamersMover`, PyRosetta initialised `-ex1 -ex2`, same score function, no residue identity
changed — then the interface rescored. This asks whether a fitting side-chain arrangement
*exists* for that backbone.

Mean per-residue interface `fa_rep`, Ab side, median over structures, REU:

| | n | as predicted | after repack | change |
|---|---|---|---|---|
| vhh experimental | 12 | 1.82 | 2.32 | +0.52 (worse) |
| vhh AF3 correct | 40 | 2.69 | **2.00** | −0.33 (−13.5 %) |
| vhh AF3 wrong | 137 | 13.96 | **7.82** | −6.81 (−48.0 %) |
| vhvl experimental | 11 | 2.00 | 4.05 | +2.30 (worse) |
| vhvl AF3 correct | 105 | 3.60 | **3.36** | −0.06 (−1.2 %) |
| vhvl AF3 wrong | 60 | 11.46 | **12.06** | +0.33 (**worse**) |

**Correct-epitope poses are repaired** — to 2.00 and 3.36 REU, which is **0.86× and 0.83× of
their own experimental structure's repacked value**. Their residual strain was a genuine,
removable rotamer slip, exactly what a ~17 % χ1 error rate (Section 6) predicts.

**Wrong-epitope poses are not.** Repacking removes 48 % of the vhh excess and **none** of the
vhvl excess (marginally worse afterwards), leaving them at **3.37× and 2.98×** their own
experimental structure and 3.9×/3.6× the repacked correct poses. For vhvl the correct/wrong
separation *widens*, 3.18× → 3.59×. Given complete freedom over every rotamer in the complex,
Rosetta cannot resolve the interface. There is nothing to find: the two backbones sit at a
separation no side-chain assignment can accommodate.

Caveat on the reference column: repacking makes the experimental structures *worse* (+0.52,
+2.30 REU) because crystallographic rotamers are fitted to diffraction data, not to REF2015. The
vhvl degradation is large and the "× its native" figures for that modality should be read with it
in mind; the within-prediction comparison does not depend on the native column. Repacking was
also run once per structure, not to convergence over seeds, so 48 %/0 % bounds how much strain
survives rotamer optimisation rather than proving no assignment exists.

**This is the result the rest hangs on.** What interface repulsion measures in a raw AF3 output
is not how well the side chains were packed. It is whether the backbone placement admits a
packing at all. Since the backbone placement *is* the epitope, the criterion is a steric readout
of the quantity one actually wants — a stronger statement than "energy detects bad packing".

## 5. Which repair destroys the signal

`v36_relax.json`: full FastRelax costs AUC 0.9923 → 0.9284 (vhh) and 0.9693 → 0.8752 (vhvl);
FPR 1.44 % → 15.83 % and 7.48 % → 24.77 %.

FastRelax does two things — repacks side chains and minimises the backbone — and Section 4 says
which one matters. Over the whole external test set, sum interface `fa_rep` separates correct from
wrong at AUC 0.9805 (vhh) and 0.9584 (vhvl) as predicted and still **0.9538 and 0.9181** after
repacking at fixed backbone, a loss of 0.027 and 0.040. Running all three states on the same
structures settles it.

**The controlled comparison — all three states on the same structures.** Stratified
subset (20 correct and 20 wrong samples per modality plus every experimental structure, 103
structures, 0 errors), with as-predicted, repack-only and FastRelax applied to clones of the same
scored pose, so the three columns are paired per structure. Mean per-residue interface `fa_rep`,
Ab side, median over structures, REU.

| | n | as predicted | repack, backbone fixed | full FastRelax |
|---|---|---|---|---|
| **Nanobody** | | | | |
| experimental | 12 | 1.82 | 2.32 | 1.17 |
| AF3 correct | 20 | 2.64 | 1.97 | 1.02 |
| AF3 wrong | 20 | **14.86** | **8.47** | **1.21** |
| *wrong / correct* | | *5.62×* | *4.31×* | ***1.19×*** |
| *AUC, sum `fa_rep`* | | **0.9850** | **0.9675** | **0.6575** |
| **Antibody** | | | | |
| experimental | 11 | 2.00 | 4.02 | 1.55 |
| AF3 correct | 20 | 3.63 | 3.13 | 1.29 |
| AF3 wrong | 20 | **11.07** | **12.10** | **1.44** |
| *wrong / correct* | | *3.05×* | *3.86×* | ***1.11×*** |
| *AUC, sum `fa_rep`* | | **0.9875** | **0.9150** | **0.8175** |

Repacking at fixed backbone costs **0.018 and 0.073** AUC. The full pass costs **0.328 and
0.170** — an 18× and 2.3× larger loss on identical structures — and collapses the separation to
1.19× and 1.11×. After relaxation the three provenances are indistinguishable: 1.17/1.02/1.21 REU
for nanobodies and 1.55/1.29/1.44 for antibodies. A wrong-epitope interface that was at 14.86 REU
is at 1.21 REU, *below* the relaxed crystal structure.

The paired per-structure deltas say the same thing without medians. Relaxation lowers interface
`fa_rep` in **20 of 20** wrong poses in both modalities, by a median of −13.71 and −9.79 REU.
Repacking lowers it in 16 of 20 (nanobody, median −5.72) and in only 8 of 20 (antibody, median
**+0.39** — it more often makes things worse).

(These AUCs are for the single summed `fa_rep` term on 40 structures per modality; the 0.928 and
0.875 above are the 36-feature classifier on 274 and 387 structures. The single term
collapses more completely than the classifier, which retains some discrimination after relaxation
from the other 35 terms.)

Repacking — the operation that could remove a rotamer artifact — leaves most of the signal
intact. Letting the backbone move removes it, because a free backbone retreats from a contact no
rotamer could fit, which is exactly the thing being measured. The signal is not fragile because
it is an artifact; it is fragile because the measurement and the repair act on the same degree of
freedom.

**Consequence for anyone using the method: score the raw predictor output.** Rebuild hydrogens if
the force field needs them; side-chain repacking is survivable; do not minimise and do not relax.

## 6. A correct epitope does not mean correct side chains

Interface defined on the native; side-chain RMSD measured after superposing each residue's own
N–CA–C, so it is rotamer error alone.

Correctly docked AF3 poses, residue-level, pooled:

| | residues | χ1 % | χ1+χ2 % | median scRMSD (Å) | > 1 Å % | > 2 Å % |
|---|---|---|---|---|---|---|
| vhh true interface | 2 080 | 82.8 | 74.9 | 0.40 | 34.2 | 13.5 |
| vhh paratope only | 965 | **77.9** | 72.6 | 0.59 | 42.4 | 18.4 |
| vhh epitope only | 1 115 | 87.1 | 77.1 | 0.28 | 27.2 | 9.2 |
| vhh elsewhere (control) | 8 565 | 86.8 | 78.8 | 0.26 | 29.3 | 10.9 |
| vhvl true interface | 6 765 | 83.3 | 75.5 | 0.40 | 35.1 | 11.6 |
| vhvl elsewhere (control) | 29 250 | 84.5 | 78.0 | 0.28 | 29.1 | 9.5 |
| vhh wrong poses, interface | 7 196 | 78.8 | 68.4 | 0.51 | 41.1 | 17.9 |
| vhvl wrong poses, interface | 4 290 | 77.4 | 66.2 | 0.56 | 42.2 | 17.3 |

**No.** About one interface side chain in six is in the wrong χ1 rotamer even when the epitope is
right; one in four taking χ1 and χ2 together. A third sit more than 1 Å off. The vhh paratope is
distinctly worse than the rest of its own chain (77.9 % vs 86.8 %, 0.59 Å vs 0.26 Å) — the CDR
loops.

Note that interface accuracy in a *correct* pose is close to AF3's accuracy everywhere else on
the same chains (82.8 % vs 86.8 %, 83.3 % vs 84.5 %): the interface is not specially bad, AF3's
side chains are simply never better than this, and a 17 % rotamer error rate suffices to leave
residual repulsion.

Link to the energy: within correct poses, a residue's own `fa_rep` rises with its own side-chain
RMSD — 2.63 → 4.53 REU from the < 0.5 Å bin to the > 2 Å bin (vhh, n = 1 671); 3.18 → 5.84 REU
(vhvl, n = 5 889). Pearson r is only 0.17 and 0.14, because repulsion is pairwise and also depends
on the partner's rotamer; the bin medians carry the finding.

## 7. What the two halves mean for how the method is described

The output resolves into two separable parts.

**The nuisance part is a rotamer artifact.** A correct-epitope model carries ~25 % wrong interface
rotamers, sits +1–2 REU above its crystal structure, and 33 % of such models contain an overlap
beyond 0.8 Å. Repacking removes that residual entirely (Section 4). So a low score does **not**
certify a realisable interface, and anything downstream needing clean geometry must repair it —
after the filtering decision, never before.

**The discriminative part is not an artifact.** The wrong-epitope excess survives complete
freedom over every rotamer in the complex, so it is not a packing choice that could have gone
otherwise. It is a property of where AF3 put the two backbones, which is the epitope.

So the energy term is best described as **a steric readout of backbone placement**, not as a
measure of physical plausibility. That framing also predicts the three things the weaker reading
would not: that repacking is survivable and backbone minimisation is not, that the criterion
transfers to coordinates the model never produced (it accepts 92.9 %/95.3 % of unseen experimental
complexes where ipTM ≥ 0.8 accepts 59.7 %/60.7 %), and that a passing score bounds the backbone
placement rather than the packing.

## 8. AF3's own clash flag never fires

`has_clash` is **0.0 in all 706** AF3Score-rescored structures — all 179 experimental and all 527
predictions, including the 31 vhh and 82 vhvl predictions carrying an overlap beyond 1.2 Å. As a
classifier on the same rows and splits as every other confidence field: AUC **0.500**, TPR
**0.0 %**. `fraction_disordered`: AUC 0.548 / 0.453.

The coordinates contain a physically impossible atom overlap. The model that wrote them reports
no clash.
