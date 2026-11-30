# Multivalent anions, surface accessibility and charge anisotropy: supporting data and code

Supporting information for

> **TODO authors** (Lam, Arshad, Bye, Lund, Curtis). *Surface accessibility and charge anisotropy
> in multivalent-anion-mediated protein interactions.* (in preparation, 2026). DOI: **TODO**

This repository contains the simulation inputs, processed simulation results and analysis code
needed to rebuild the simulation figures of the manuscript and its SI. Faunus outputs that are too
large for git (anion density maps, per-window raw files) are archived on Zenodo:
**TODO raw-data DOI**.

It covers the simulations only. The measured second virial coefficients and solubilities (the
bottom row of Figure 2, and Figure 3) are not redistributed here; see the references in the paper.

Code and data are released under [CC BY 4.0](LICENSE). Please cite the paper and this record.

## Rebuild the figures (about 2 minutes)

Requires [uv](https://docs.astral.sh/uv/). Every dependency is pinned in `uv.lock` (Python 3.10).

```
uv sync                                   # add --extra render for the two PyMOL images
uv run python analysis/make_figures.py    # all figures -> figures/main, figures/si
uv run python analysis/make_figures.py fig4 figS_pmf   # or just some of them
```

With `make` available, `make figures` does the same (see [Code style](#code-style) for all targets).

The figure scripts read only committed tables (`data/derived`, `data/processed`,
`data/pdb_survey`), so no download is needed. Outputs are byte-reproducible:
rerunning gives identical files, so `git status` shows nothing.

| Figure | Content | Script | Output |
|---|---|---|---|
| 1 | Protein–protein PMFs, main pH, all valencies | `fig1_pmfs.py` | `figures/main/fig1_pmfs` |
| 2 | Simulated vs measured b22 | `fig2_b22.py` ‡ | `figures/main/fig2_b22.png` |
| 3 | Lysozyme solubility and b22 with polyphosphates (measured only) | not in this repository | |
| 4 | Protein–protein multipole energies vs separation | `fig4_multipoles.py` | `figures/main/fig4_multipoles` |
| 5 | Anion population per Arg / Lys (WT, all-Arg, all-Lys) | `fig5_residue_populations.py` | `figures/main/fig5_residue_populations` |
| 6 | Net enclosed charge Z_enc | `fig6_net_enclosed_charge.py` | `figures/main/fig6_net_enclosed_charge` |
| 7 | Anion binding vs local potential and charge-site area | `fig7_potential_binding.py` | `figures/main/fig7_potential_binding` |
| 8 | Arg/Lys accessibility and B-factors across the PDB | `fig8_pdb_survey.py` | `figures/main/fig8_pdb_survey` |
| S1 | Coarse-grained models (PyMOL) | `figS_model_structures_pymol.py` † | `figures/si/figS_model_structures` |
| S2–S4 | WT PMFs at pH 5/7/9, all salts | `figS_pmf_series.py` | `figures/si/figS_pmf_{protein}` |
| S5 | WT b22 vs pH | `figS_b22_vs_pH.py` | `figures/si/figS_b22_vs_pH` |
| S6–S14 | Multipole energies across pH (protein × term) | `figS_multipoles_pH.py` | `figures/si/figS_multipole_{protein}_{id,dd,iq}` |
| S15 | Anion population per Arg / Lys, all conditions | `figS_residue_populations_all.py` | `figures/si/figS_residue_populations_all` |
| S16 | Anion excess at 1, 5 and 30 Å | `figS_anion_excess_distance.py` | `figures/si/figS_anion_excess_distance` |
| S17 | Z_enc across pH | `fig6_net_enclosed_charge.py` | `figures/si/figS_net_enclosed_charge_pH` |
| S18–S19 | Binding vs potential / area across pH | `figS_binding_vs_descriptors_pH.py` | `figures/si/figS_{potential,area}_binding_pH` |
| S20 | Surface electrostatic potential (PyMOL) | `figS_potential_map_pymol.py` † | `figures/si/figS_potential_map` |
| Table | Arg/Lys accessibility, atomistic and coarse-grained | `analysis/derive/accessibility_table.py` | `figures/si/table_accessibility.tex` |

SI numbering follows the SI draft of 27 October 2026. † Needs PyMOL (`uv sync --extra render`); the
published images are committed, and `make_figures.py` skips these two scripts if PyMOL is missing.
‡ Plots measured b22 alongside the simulations, so it runs only if the measured table is supplied as
`data/experimental/b22_experimental.csv` (format in the script header); `make_figures.py` skips it
otherwise. The simulated b2* it shows are in `data/derived/b22_simulated.csv`.

## Rebuild the tables from the simulation outputs

`data/derived` holds the tables the figures read. To regenerate them, download the Zenodo archive,
unpack it to `./raw` (or set `RAW_DATA=/path`), then:

```
uv run python analysis/make_derived.py --check   # rebuild and compare with the committed tables
uv run python analysis/make_derived.py           # rebuild and keep
```

Without the archive, the steps that need density maps are skipped and the rest still run. Every step
reproduces the committed tables exactly (max |difference| 0). The PDB survey
(`analysis/derive/pdb_survey.py`) queries RCSB live, so it is not part of this; the structure list
and per-residue results it produced are in `data/pdb_survey/`.

## Rerun the simulations

`simulations/` contains the exact input of every run: 252 WT single-protein ion-binding runs,
168 all-Arg / all-Lys label-swap runs and 252 WT two-protein PMFs, plus the crystal structures and
coarse-grained models. All runs used Faunus v3.0.0-beta.2-52-g8ca9a97
([github.com/mlund/faunus-rs](https://github.com/mlund/faunus-rs), commit 8ca9a97, with local
changes in **TODO patch file**). Each run directory is self-contained:

```
cd simulations/ion_binding/lysozyme_WT_ph7/single-lysozyme_WT_ph7-Cs0.01-anion4
faunus -o equil_output.yaml run -i equil.yaml -s state.yaml
faunus -o output.yaml run -i input.yaml -s state.yaml

cd simulations/pmf/lysozyme_WT_ph7/pmf-lysozyme_WT_ph7-Cs0.01-anion4
faunus umbrella -i input.yaml -j 34 -o pmf.csv      # -j = number of windows (34/38/40)
```

How the inputs were generated, and checks that the generators reproduce them, are in
[`simulations/setup/README.md`](simulations/setup/README.md).

## Methods → code

Where each quantity in the paper is computed, and where its parameters are set. Scripts are in
`analysis/derive/` unless a path is given; constants are named at the top of each script.

| Quantity | Computed in | Parameters and conventions |
|---|---|---|
| Coarse-grained models (beads, charge sites, pH-dependent charges) | cgkitten v0.1.0; committed in `simulations/structures/cg_models` | `simulations/setup/README.md` |
| Simulations: ion binding (Γ, residue counts, density maps) and two-protein PMFs | Faunus, inputs in `simulations/` | Every setting is in each run's `input.yaml`; generators in `simulations/setup/` |
| PMF w(R) | Faunus `umbrella` (hard-wall windows), `data/processed/pmf/*/pmf.csv` | Windows, width and range in the PMF `input.yaml` |
| PMF reference (w → 0 far away) | `b22_simulated.py` `b2star`; `figures/fig1_pmfs.py` `pmf` | Mean over the outermost 15 % of separations is set to zero |
| Reduced b2* | `b22_simulated.py` `b2star` | b2* = 1 + (3/σ³)∫(1 − e^(−w))r²dr, σ = first sampled separation; envelope from 20/15/10 % references (`QSET`); \|b2*\| > 200 dropped (`BLOWN`) |
| Ionic strength of the ions in the box | `b22_simulated.py` `ions_and_volume` | ½(N₊ + z²N₋)/(N_A V) |
| Multipole energies U_qμ, U_μμ, U_qΘ vs R | Faunus `MultipoleDistribution`; pooled in `analysis/common.py` `pool_multipoles` (via `multipoles.py`) | Window means weighted by each window's samples in the 2 Å bin; kJ/mol → k_BT with `KT_KJMOL` |
| Contact + well statistics, truncation flag | `figures/figS_multipoles_pH.py` | Ranges `REGION`; flag when \|tot − exact\| > `TRUNC` = 0.5 k_BT |
| Anion excess Γ(δ) | Faunus `PreferentialInteraction`; read in `ion_excess.py` `profile` | Domain includes the excluded volume; shell to 30 Å in 0.5 Å steps (`input.yaml`) |
| Raw counts N(δ), net enclosed charge Z_enc(δ) | `ion_excess.py` | N = Γ + c(V_excl + V_shell); V from `union_of_balls` (grid `--grid` 0.5 Å); Z_enc = Z_p + N₊ − \|z\|N₋; δ = `DELTAS` |
| Per-residue anion population N_δ | `analysis/density_map.py` (`load_run`, `assign_voxels`), used by `residue_populations_fig5.py`, `residue_populations_all.py`, `residue_descriptors.py` `populations` | Power tessellation over beads and charge sites; contact radius σ/2 + r_lig; map × box-average density (`faunus_io.map_density`); δ = 1 Å |
| Local potential φ at each Arg/Lys | `residue_descriptors.py` `potentials` | Debye–Hückel, κ² = 8π l_B I, I = 50 mM (`KAPPA`, `L_BJERRUM` in `common.py`); at the side-chain charge site, every other protein charge included |
| Charge-site and bead accessible area | `residue_descriptors.py` `areas` | Probe = anion radius `PROBE` 2.0 Å; `SPHERE_POINTS` 960 |
| Binding–φ fit, Spearman ρ, Arg deficit | `residue_descriptors.py` `condition_stats` | Linear fit of N₁ on φ over all Arg+Lys; deficit = mean Arg (fit − observed) / mean N₁ |
| Atomistic SASA, RSA, charged-group SASA | `accessibility_table.py` | FreeSASA Lee–Richards, 1.4 Å probe; RSA maxima Tien et al. 2013 (`MAXASA`) |
| PDB survey: structure set, completeness, RSA, B | `pdb_survey.py` | X-ray ≤ 2.0 Å, 80–400 residues, 30 % identity cluster representatives; side chain complete with occupancy ≥ 0.5; B of the charged N atoms (`NATOMS`) |
| Arg vs Lys B-factor difference | `bfactor_regression.py` | z-normalised within structure (≥ 6 Arg+Lys); within-protein fixed effects; bootstrap over structures (400, seed 0) |
| Matched-exposure B-factor bins (Fig 8F) | `figures/fig8_pdb_survey.py` | RSA bin edges in the script; bootstrap over structures (300, seed 0) |

Readers for every Faunus file type are in `analysis/faunus_io.py`, so all scripts parse them the same
way.

## Layout

```
analysis/
  common.py            paths, constants, plot style, multipole pooling
  faunus_io.py         readers for Faunus files (topology, xyz, output.yaml, density maps)
  density_map.py       density map -> residues (power tessellation), shared by three derive scripts
  make_figures.py      runs analysis/figures/*
  make_derived.py      runs analysis/derive/*
Makefile               figures, derived, format, lint and check targets
  figures/             one script per figure (plotting only)
  derive/              simulation outputs -> data/derived
data/
  processed/           small Faunus outputs per run (Gamma, residue counts, RDFs, PMFs, multipoles)
  derived/             analysis tables read by the figure scripts
  pdb_survey/          RCSB-wide Arg/Lys accessibility survey
figures/main, figures/si   generated figures (committed)
simulations/
  structures/          crystal structures and the coarse-grained models used
  setup/               input generators and templates
  ion_binding/  ion_binding_labelswap/  pmf/     inputs of every run
zenodo/                how the raw archive is built and what it contains
```

Column definitions for every table are in [`data/README.md`](data/README.md).

## Code style

The analysis code is formatted and linted with [ruff](https://docs.astral.sh/ruff/), pinned in
`uv.lock` as a development dependency (configuration under `[tool.ruff]` in `pyproject.toml`). The
`Makefile` has targets for both, all run through uv:

```
make format     # format analysis/ and zenodo/ with ruff
make lint       # lint them with ruff
make check      # formatting and lint checks only, no changes: run before committing
make figures    # rebuild every figure (= uv run python analysis/make_figures.py)
make derived    # rebuild data/derived from the Zenodo data and compare (= make_derived.py --check)
```

Without `make`, run the same commands directly, e.g. `uv run ruff format analysis zenodo` and
`uv run ruff check analysis zenodo`.

## Things to know

- **Density-map populations.** Per-residue anion populations (Figs 5, 7, S15, S18–S19) come from
  Faunus's 1 Å anion density map, converted to ion numbers with the box-average anion density that
  Faunus normalises the map by. The whole-protein total agrees with Faunus's directly counted
  population to within 1–2 %.
- **Three SI multipole curves average fewer windows.** For α-Cgn at 50 mM (pH 5, z = −3 and −4;
  pH 9, z = −4), 4–6 of the 40 umbrella windows wrote no multipole output, so those curves average
  34–36 windows (`data/derived/multipoles_pH_coverage.csv`). A rerun is in progress. **TODO: remove
  once updated.**
- **The coarse-grained charges are not regenerated.** cgkitten assigns titratable charges
  stochastically, so use the committed models (see `simulations/setup/README.md`).
- **b22 reference.** Each PMF is shifted so the mean over its outermost 15 % of separations is
  zero before integrating for b22 (`analysis/derive/b22_simulated.py`).

## Contact

**TODO** corresponding author and contact address
