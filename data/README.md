# Data dictionary

All tables are UTF-8 CSV with a header row. Lengths are in Å, energies in k_BT unless the column
says kJ/mol, concentrations in M or mM as named, charges in units of the elementary charge e.
T = 298.15 K, k_BT = 2.4789 kJ/mol, Bjerrum length 7.0057 Å.

Shared columns:

| column | meaning |
|---|---|
| `protein` | `lysozyme` (PDB 2CDS), `ribonuclease` (RNase A, 5RSA), `acgn` (α-chymotrypsinogen A, 2CGA) |
| `pH` | pH at which the coarse-grained charges were assigned (5, 7, 9) |
| `variant` | `WT`; `ARG` / `LYS` = every Lys relabelled Arg / every Arg relabelled Lys (same coordinates and charges) |
| `z`, `anion_valency` | anion valency, −1 to −4 (`anion_valency` keeps the sign of the original table) |
| `Cs_nominal_M`, `Cs_M`, `Cs_mM` | nominal added-salt concentration (1, 2, 5, 10, 20, 40, 50 mM) |
| `I_mM`, `I_nominal_mM` | nominal ionic strength from the added salt; `I_counts_M` is computed from the ions actually in the box |

## `processed/` — Faunus outputs per run

Directory names encode the condition: `{protein}_{variant}_ph{pH}/single-…-Cs{M}-anion{|z|}`
(ion binding) or `pmf-…` (PMF). Files are Faunus's own output, unchanged.

- `ion_binding/…/output.yaml`: run summary, including the `PreferentialInteraction` results.
- `gamma_{anion,cation}.csv`: preferential-interaction coefficient Γ(δ) against distance δ from the
  protein surface. Γ = ⟨N⟩ − c·Vol(D(δ)), where the domain D includes the protein's excluded volume.
- `residues_{anion,cation}.csv`: ion counts assigned to each residue.
- `rdf_{RES}_{ion}.csv`: residue–ion radial distribution functions.
- `sdf_reference.xyz`: protein frame for the density maps (the maps themselves are on Zenodo).
- `manifest.csv`: every WT ion-binding run (`Zp` net protein charge, box size, ion counts, steps,
  Debye length). `gamma_usable` is `MARGINAL` when the Debye length is not well inside the box
  (box/2 − R_protein − 30 Å).
- `pmf/…/pmf.csv`: PMF w(R) (`cv` = centre-of-mass separation, Å; `pmf_kT`, `stderr_kT`).
- `pmf/…/histogram_by_window.csv`: per-window umbrella histograms (one row per window and bin).
- `pmf/…/multipole_dist_by_window.csv`: Faunus `MultipoleDistribution` per window, in **kJ/mol**:
  `exact` full Coulomb energy, `tot` multipole sum, `ii` / `id` / `dd` / `iq` charge–charge,
  charge–dipole, dipole–dipole and charge–quadrupole terms; the remaining columns are Faunus's
  orientational correlation diagnostics.

## `derived/` — analysis tables (script in `analysis/derive` or `analysis/figures`)

| table | made by | content |
|---|---|---|
| `b22_simulated.csv` | `b22_simulated.py` | reduced b2* = 1 + (3/σ³)∫(1 − e^(−w))r²dr, σ = first sampled separation; PMF referenced to the mean of its outer 15 % (`b2_lo`/`b2_hi`: lowest and highest b2* over outer 20, 15 and 10 % references); `Zp_assigned` net charge |
| `multipoles.csv` | `multipoles.py` | window-averaged multipole energies (k_BT) vs R: `Uqmu` charge–dipole, `Umumu` dipole–dipole, `UqTheta` charge–quadrupole, `tot`, `exact`, `trunc_abs` = \|tot − exact\| |
| `multipoles_pH_full_precision.csv`, `multipoles_pH_coverage.csv`, `multipoles_pH_contact_well_stats.csv` | `figS_multipoles_pH.py` | the same at full precision with all terms; windows with multipole output per run; contact+well means |
| `ion_excess.csv` | `ion_excess.py` | per condition and δ = 1, 5, 12, 30 Å (suffix `_δ`): `gamma_{anion,cation}` (+ `_err`), raw counts `N_*`, domain and shell volumes (Å³), `Q_ion` = Γ₊ − \|z\|Γ₋, `Z_enc` = Z_p + N₊ − \|z\|N₋ (net enclosed charge), `bulk_corr`, `identity_resid` (consistency check, ≈0); bulk concentrations `c_*_A3` in Å⁻³ |
| `residue_populations_fig5.csv` | `residue_populations_fig5.py` † | mean anion population within δ = 1 Å per Arg (`arg`) and per Lys (`lys`), whole protein (`total`) |
| `residue_populations_all.csv` | `residue_populations_all.py` † | the same for all 252 WT conditions |
| `residue_descriptors.csv` | `residue_descriptors.py` † | per basic residue: anion population `N_δ`, domain volume `V_δ`, excess `G_δ` (δ = 1, 2, 5 Å); Debye–Hückel potential `phi` (βeφ, dimensionless) at the side-chain charge site; power-Voronoi surface areas (Å²) of the charge site and bead; `N_fitted` linear fit of N₁ on φ |
| `residue_descriptors_stats.csv` | `residue_descriptors.py` † | per protein / pH / valency: Spearman ρ of N₁ with φ and with area, fit, Arg deficit |
| `fig7_potential_binding_source.csv`, `…_stats.csv` | `fig7_potential_binding.py` | the Figure 7 points and correlations |
| `figS_potential_map.csv` | `figS_potential_map_pymol.py` | βeφ evaluated at each residue for the surface map |
| `accessibility_residues.csv`, `accessibility_summary.csv`, `accessibility_structure_checks.csv` | `accessibility_table.py` | per Arg/Lys: atomistic SASA and RSA (FreeSASA), coarse-grained bead and charge-site areas; agreement statistics |
| `bfactor_*.csv`, `bfactor_counts.md` | `bfactor_regression.py` | Arg vs Lys within-structure z-normalised B-factors of the charged N atoms; protein-level bootstrap (seed 0) |

† needs the Zenodo density maps; without them `make_derived.py` skips it.

The density-map populations (†) are converted with the box-average anion density that Faunus
normalises the map by; the whole-protein total agrees with Faunus's direct count to within 1–2 %.

## `pdb_survey/`

From `analysis/derive/pdb_survey.py` (RCSB cluster representatives, August 2026).

- `pdb_ids.txt`: the 8,728 structures with measured residues.
- `pdb_survey_residues.csv`: one row per Arg/Lys. `rsa` relative SASA (FreeSASA, Tien et al. 2013
  maxima), `sasa_residue` (Å²), `n_sasa` and `n_sasa_per_N` SASA of the charged N atoms, `bfac_N` mean
  B-factor of those atoms, `complete` side chain fully modelled.
- `pdb_survey_proteins.csv`: per structure with ≥3 complete Arg and ≥3 complete Lys (7,521), Arg and Lys means and their
  differences `d_*`.
