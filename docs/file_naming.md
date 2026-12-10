# File naming

Every per-prediction row in this deposit is keyed by one identifier:

```
<pdb>_Abseq<a>-<b>---Agseq<c>-<d>_<source>_<model_id>
```

| part | meaning |
|---|---|
| `<pdb>` | four-character PDB accession, lower case |
| `Abseq<a>-<b>` | residue range of the antibody block after the S2 renumbering |
| `Agseq<c>-<d>` | residue range of the antigen block |
| `<source>` | `AlphaFold3` (predicted), `SAbDab` or `rcsb` (experimental) |
| `<model_id>` | AF3 sample index, or the experimental entry id |

Stage S2 renumbers residues sequentially across the whole complex, so those two ranges say
directly which chains are antibody and which are antigen. That is what
`pipeline/s5_interface_energy/chain_roles.py` reads; it was validated on all 4,231 archived
structures, 2,425 of them resolved from the residue ranges and 1,806 from the chain-length
fallback for files that number residues per chain.

One PDB entry can appear under two different ranges, when AlphaFold3 returned slightly different
construct lengths. That is why the antibody benchmark is described as 116 pairs over 115 PDB
identifiers.

Feature columns are `<modality>_<side>_<term>`, for example `vhh_Ab_fa_rep`: modality `vhh`
(nanobody-antigen) or `vhvl` (antibody-antigen), side `Ab` or `Ag`, and one of the 18 REF2015
terms.

External-test conformations are keyed `<pdb>_<n>_seed_<seed>_sample_<k>`, and NeuroMab
predictions `fold_<clone>_<seed>_model_<n>`.
