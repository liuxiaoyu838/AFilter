# AFilter

**Machine-learning interface-energy filtering of AlphaFold3-predicted antibody-antigen complexes**

Code and data accompanying:

> *AFilter: Improved Antibody Epitope Prediction by Machine Learning-Optimized Interface Energy
> Filtering of AlphaFold3-Predicted Complex* - Xiaoyu Liu, Peng Gong, Chenli Liu,
> George M. Church, Yu YoSean Wang (2026).

AlphaFold3 places the antibody at the wrong epitope in roughly two thirds of antibody-antigen
complexes. AFilter turns a physical signature of those failures - elevated van der Waals repulsion
at the paratope-epitope interface - into a per-prediction accept/reject decision that costs under
a second per conformation and needs no re-docking.

```
SAbDab / RCSB curation -> AF3 prediction -> hydrogen rebuild -> DockQ & iRMSD
   -> Rosetta REF2015 interface energy decomposition (18 Ab-side + 18 Ag-side terms)
   -> Random Forest on the top-10 terms -> accept / reject
```

---

## Quick start

```bash
conda env create -f environment.yml && conda activate afilter
export AFILTER_ROOT="$PWD"
python tools/verify_release.py
```

`tools/verify_release.py` checksums every shipped file against `MANIFEST.csv` and then re-derives
the headline numbers from `data/`. It needs no licensed software and should end with
`all checks passed`.

To load the model objects in `models/` you need **scikit-learn 1.0.2**; they will not unpickle
under 1.9+. They were written with `joblib`, so read them with `joblib.load`, not `pickle.load`,
which fails part way through the stream:

```python
import joblib
m = joblib.load("models/vhvl_seed92618952/random_forest_model_iteration_92618952_fold_4.pkl")
m["model"]              # RandomForestClassifier, 100 trees, max_depth 5
m["features"]           # the ten energy terms, in the order the model expects
m["optimal_threshold"]  # 0.6109
```

To re-run the structural stages you also need PyRosetta (academic licence), PyMOL and DockQ.
See [`INSTALL.md`](INSTALL.md).

---

## Repository map

| path | contents |
|---|---|
| `pipeline/s0_curation/` | SAbDab download index, redundancy and resolution filtering, chain-order correction |
| `pipeline/s1_remove_h/` | PyMOL hydrogen stripping |
| `pipeline/s2_add_h/` | PyRosetta hydrogen rebuild and sequential renumbering |
| `pipeline/s3_completeness/` | missing-residue and chain-completeness checks |
| `pipeline/s4_dockq_rmsd/` | superposition, overall RMSD, DockQ / iRMSD / LRMSD |
| `pipeline/s5_interface_energy/` | per-residue REF2015 interface energy extraction and aggregation |
| `pipeline/s6_feature_matrix/` | merge RMSD + DockQ + energies into the modelling matrices; splits |
| `pipeline/s7_training/` | Random Forest training, 5-fold CV, seeded replicates, feature importance |
| `pipeline/s8_validation/` | scoring every trained model on the held-out split, final selection |
| `data/` | every tabular result (see below) |
| `models/` | the selected five-fold model objects (`.pkl`, scikit-learn 1.0.2) |
| `structures/MANIFEST.csv` | index of the 4,231 PDB files, archived separately as `AFilter_structures_v1.0.0.zip` (0.55 GB packed) |
| `verification/` | a re-derivation of every number the manuscript reports |
| `data/af3_confidence/` | the AF3Score ipTM scores for the 706 validation structures |
| `docs/` | pipeline, data dictionary, file naming, structures, release notes |
| `tools/verify_release.py` | the self-check |

### Data

| path | contents |
|---|---|
| `data/modelling_matrices/no_relax_{vhh,vhvl}_interface_energies_5.csv` | **the two modelling matrices**: `pdb_id`, 5 quality metrics, 36 energy features, `output` |
| `data/splits/New_{vhh,vhvl}_{train,valid}_set.csv` | the 80/20 split actually used (1,172 / 278 and 2,120 / 428 rows) |
| `data/dockq_rmsd/` | per-prediction DockQ, F1, iRMSD, LRMSD and overall RMSD |
| `data/interface_energies/{vhh,vhvl}/` | 36 per-term tables per modality, each holding the per-complex mean **and** sum |
| `data/importance/` | the 500-run x 36-feature importance matrices behind Figure 2B |
| `data/model_eval_logs/` | 102,500 (VHH) and 80,000 (VHVL) model evaluations on the validation split |
| `data/external_test/` | the June-November 2025 test set: 12 + 12 complexes x 15 conformations |
| `data/neuromab/neuromab_685_predictions.csv` | the 685 NeuroMab predictions behind Figures 4C and 4D |
| `data/figure_source/` | **183 tables extracted from the GraphPad Prism project files**, one per panel |
| `data/curation/` | the SAbDab export and every intermediate curation table |

---

## Dataset at a glance

| table | rows | note |
|---|---|---|
| `no_relax_vhh_interface_energies_5.csv` | 1,465 | 1,126 AF3 predictions + 270 SAbDab + 69 external |
| `no_relax_vhvl_interface_energies_5.csv` | 2,620 | 1,728 AF3 predictions + 776 SAbDab + 116 external |
| `New_vhh_{train,valid}_set.csv` | 1,172 / 278 | validation set class-balanced to 139 / 139 |
| `New_vhvl_{train,valid}_set.csv` | 2,120 / 428 | validation set class-balanced to 214 / 214 |
| AF3 benchmark | 1,035 (VHH) and 1,740 (VHVL) conformations | 3 seeds x 5 diffusion samples |
| external test | 12 + 12 complexes / 180 + 180 conformations | PDB accession June-November 2025 |

Label rule: positive = DockQ > 0.49 **and** iRMSD < 2.0 A; negative = DockQ <= 0.40 **or**
iRMSD >= 2.0 A; the ambiguous band is dropped. The rule reproduces every label in both matrices
with zero disagreements.

### Two things to know before you use the features

1. **The 36 features are sums over interface contact residues, not per-residue means.** Each
   per-term table carries both an `*_avg` and an `*_total` column; the modelling matrices use
   `*_total`. A sum scales with the number of contact residues, so the feature partly encodes
   interface size. The manuscript text describes them as means; the data is unambiguous, on all
   147,060 cells.
2. **The experimental reference structures sit in the training and validation sets as positive
   examples.** 44.6 % of VHH and 54.7 % of VHVL validation positives are crystal structures, while
   every negative is an AF3 model. On the same 36 features a classifier separates experimental
   structures from correctly docked AF3 models at AUC 0.995, so part of the reported
   discrimination is that task rather than correct-versus-incorrect docking. Scores with the
   confound removed are in `verification/`.

---

## Reproducing each stage

```bash
# S0  curation (pure Python, no licensed software)
python pipeline/s0_curation/non-redundant.py

# S4  DockQ / iRMSD   (needs DockQ + the structure archive)
python pipeline/s4_dockq_rmsd/RMSD_vhh.py
python pipeline/s4_dockq_rmsd/vhh-json.py && python pipeline/s4_dockq_rmsd/dockq_vhh.py

# S5  interface energies   (needs PyRosetta + the structure archive)
python pipeline/s5_interface_energy/complex_vhh-Ab_interface.py
python pipeline/s5_interface_energy/complex_Ab_energies_vhh.py

# S6  modelling matrices and splits
python pipeline/s6_feature_matrix/vhh_re_csv.py

# S7  training
python pipeline/s7_training/vhh_code/loop.py

# S8  validation and model selection
python pipeline/s8_validation/vhh_valid.py
```

`AFILTER_ROOT` is optional: each script walks up from its own location to find the repository
root. Per-stage inputs, outputs and the figure panels they feed are in
[`docs/pipeline.md`](docs/pipeline.md).

Chain roles - which chains are antibody and which antigen - are **not** stored in the archive.
They are recoverable exactly from the residue ranges in each file name, because stage S2 renumbers
residues sequentially: `pipeline/s5_interface_energy/chain_roles.py` implements the rule and was
validated on all 4,231 structures.

---

## Verification

`verification/` re-derives, at full scale, every number the manuscript reports. It carries only
the analyses the manuscript describes; exploratory work that did not reach the paper is not in
this deposit.

| document | what it covers |
|---|---|
| [`VERIFICATION.md`](verification/VERIFICATION.md) | every quantitative claim, against the archive |
| [`REPRODUCTION.md`](verification/REPRODUCTION.md) | the commands, the environment, and what each script needs |
| [`IPTM.md`](verification/IPTM.md) | the ipTM baseline of Figures 3E and 3F |
| [`BASELINES.md`](verification/BASELINES.md) | the like-for-like comparison behind Figure 3F |
| [`MECHANISM.md`](verification/MECHANISM.md) | the steric argument of the Discussion: repacking, rotamers, the clash flag |
| [`TRANSFER.md`](verification/TRANSFER.md) | the cross-predictor test of Supplementary Note S3 |
| [`CONFOUND.md`](verification/CONFOUND.md) | the experimental-structure confound Figure 3F addresses |
| [`KNN.md`](verification/KNN.md) | why k-nearest neighbours is excluded from Figure 3C |

This folder is the verification record, not part of the method. Delete it if you want the project
alone.

---

## Software requirements

* Python 3.9.
* **scikit-learn 1.0.2** to load `models/*.pkl`.
* **PyRosetta** - stages S1, S2, S5. Licensed; install separately, not redistributable.
* **PyMOL** - stage S1.
* **DockQ** and **pdb2sql** - stages S4 and S5.
* AF3 inference is not part of this repository; only its output coordinates are redistributed.

---

## Data availability

All tabular results and the selected model objects are in this repository.

The **4,231 PDB structures are not in git**: 2.50 GB unpacked. They are indexed in
[`structures/MANIFEST.csv`](structures/MANIFEST.csv) and archived separately as
`AFilter_structures_v1.0.0.zip` (0.55 GB packed, SHA-256 `3abe34f34f7890e12a6b16ccee3fd8a4dfb9605c3f355a7054e43916edaece40`),
which carries the two structure directories, the manifest and its own README.
[`docs/structures.md`](docs/structures.md) gives the restore layout and checksum commands.

Experimental structures are public PDB / SAbDab entries. AF3 models were generated in this study.
No human-subject or clinical data are involved.

### Not present in this archive

Listed rather than silently omitted:

1. **AF3 confidence output for the 4,231-structure corpus.** The generation runs' own
   `summary_confidences.json` survives in exactly 18 of the 19,493 archived files, all for three
   Figure 1 demonstration complexes. The ipTM baseline *is* reproducible — the authors supplied an
   AF3Score re-scoring of the 706 validation structures, shipped here as
   `data/af3_confidence/` and analysed in [`verification/IPTM.md`](verification/IPTM.md) — but
   those are re-scored confidences, not the ones AF3 emitted while predicting.
2. **Plotting code.** All panels were drawn in GraphPad Prism; the extracted panel data is in
   `data/figure_source/`.
3. **The 95 %-identity clustering step.** Only its output is archived; everything downstream
   reproduces.
4. **`Ab_chain.txt` / `Ag_chain.txt`.** The `old_chain_id/` tree they were copied from survives as
   empty directories. `chain_roles.py` recovers the same roles from the file names.
5. **The antibody-side DockQ aggregation script.** The archived `vhvl-json.py` reproduces none of
   the 1,830 antibody values; the rule was recovered and is shipped as
   `pipeline/s4_dockq_rmsd/dockq_aggregate.py`.
6. **The ~1,000 per-replicate training directories.** Only the selected runs keep their `.pkl`;
   all 182,500 evaluation records are complete.

---

## Licence

* Source code: MIT - [`LICENSE`](LICENSE).
* Data tables, documentation and derived structures: CC BY 4.0 - [`LICENSE-DATA`](LICENSE-DATA).

## Citation

If you use this code or data, please cite the paper:

> Xiaoyu Liu, Peng Gong, Chenli Liu, George M. Church, & Yu YoSean Wang (2026).
> AFilter: Improved Antibody Epitope Prediction by Machine Learning-Optimized
> Interface Energy Filtering of AlphaFold3-Predicted Complex. bioRxiv.
> https://doi.org/10.1101/2026.08.16.745116 (v2)

Machine-readable metadata are in [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json).

Processed structures archive (`AFilter_structures_v1.0.0.zip`): <https://doi.org/10.5281/zenodo.25050507>

## Contact

Corresponding authors:

* Xiaoyu Liu - lxy@njmu.edu.cn
* Chenli Liu - cl.liu@siat.ac.cn
* George M. Church - gchurch@genetics.med.harvard.edu
* Yu YoSean Wang - yosean.wang@cityu.edu.hk
