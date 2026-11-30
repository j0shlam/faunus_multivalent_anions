# Raw Faunus outputs (Zenodo record)

Raw-data record for **TODO paper title / DOI**. Code, inputs, processed results and figures are in
the GitHub repository **TODO URL** (archived as **TODO software DOI**). This README is also the
description of the Zenodo record.

Licence: CC BY 4.0.

## Contents

| archive | runs | files | unpacked |
|---|---|---|---|
| `ion_binding.tar.gz` | 252 WT single-protein ion-binding runs (3 proteins × pH 5/7/9 × 7 salts × 4 valencies) | 6,804 | 4.8 GB |
| `ion_binding_labelswap.tar.gz` | 168 all-Arg / all-Lys label-swap runs at each protein's main pH | 4,424 | 3.2 GB |
| `pmf_lysozyme.tar.gz` | 84 WT two-protein umbrella PMFs, 34 windows each | 49,575 | 5.1 GB |
| `pmf_ribonuclease.tar.gz` | 84 WT PMFs, 38 windows each | 55,944 | 5.8 GB |
| `pmf_acgn.tar.gz` | 84 WT PMFs, 40 windows each | 57,536 | 6.1 GB |
| `MANIFEST.tsv` | path, size and SHA-256 of every file inside the archives | | |
| `SHA256SUMS` | SHA-256 of each archive | | |

**TODO: update counts after the α-Cgn multipole rerun and the 50 Å shell reruns are added.**

All runs used Faunus v3.0.0-beta.2-52-g8ca9a97 (github.com/mlund/faunus-rs). Each run directory
contains its own inputs (`input.yaml`, `topology.yaml`, structure `.xyz`, plus `equil.yaml` and
`run.slurm` for ion-binding runs), so every directory documents exactly how it was produced.

## Use

```
sha256sum -c SHA256SUMS                  # verify the download
cd <repository root>
for f in /path/to/*.tar.gz; do tar -xzf "$f"; done     # creates ./raw/
uv run python analysis/make_derived.py --check
```

Only the anion density maps (`sdf_anion.dx`) are needed to rebuild the repository tables; the rest
is the complete record of each run.

## Files

Ion-binding runs (`raw/ion_binding*/{protein}_{variant}_ph{pH}/single-…-Cs{M}-anion{|z|}/`):

- `output.yaml`, `equil_output.yaml`: Faunus run summaries (moves, energies, analysis results).
- `sdf_anion.dx`, `sdf_cation.dx`: ion number density around the fixed protein, OpenDX format,
  1 Å voxels, in the protein frame given by `sdf_reference.xyz`.
- `gamma_*.csv`, `residues_*.csv`, `rdf_*.csv`: preferential-interaction profiles, per-residue ion
  counts and residue–ion RDFs (also in the repository under `data/processed/`).
- `energy_protein_{anion,cation}.csv`: protein–ion energy time series.
- `state.yaml`: final configuration.

PMF runs (`raw/pmf/{protein}_WT_ph{pH}/pmf-…/`): `pmf.csv`, and per window
(`umbrella_states/window{i}/`) the umbrella histogram (`histogram.yaml`), `output.yaml`,
`state.yaml`, protein–protein multipole energies (`multipole_dist.csv`, kJ/mol), time series of the
total energy (`energy_total.csv`) and protein orientation (`orientation_cos.csv`), and per-window
Γ, residue counts and RDFs. Three α-Cgn 50 mM runs lack `multipole_dist.csv` in 4–6 windows
(see the repository README).
