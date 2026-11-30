#!/usr/bin/env python3
"""Descriptors of every Arg and Lys for Figure 7 and its SI version -> data/derived/residue_descriptors.csv

Three WT proteins at pH 5, 7 and 9; monovalent anions at 50 mM and tetravalent at 5 mM (both nominal
I = 50 mM). Per residue:
  * phi: Debye-Hueckel potential l_B sum_j q_j exp(-kappa r)/r at the residue's side-chain charge site
    (its first positive site) from every other charge in the protein, with kappa^2 = 8 pi l_B I
    (1/kappa = 13.73 A at 50 mM) and the charges of each pH's model. The N-terminal charge carried by
    K1 of lysozyme and RNase A is included.
  * areas: accessible area of the side-chain charge site, of the nearest charge site and of the bead,
    with the anion (radius 2.0 A) as probe, on a 960-point sphere per site against all other sites.
  * N_delta, V_delta, G_delta: anion population, domain volume and excess G = N - c_bulk V within
    delta = 1, 2, 5 A beyond contact, from the anion density map assigned to residues by power
    tessellation (analysis/density_map.py).
Also writes residue_descriptors_stats.csv: per protein, pH and valency, Spearman rho of N_1 with phi
and with area, a linear fit of N_1 on phi, and the mean Arg deficit from that fit.

Needs   the Zenodo density maps (raw/ion_binding/*/sdf_anion.dx); everything else is committed.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DERIVED, L_BJERRUM, PHS, PROCESSED, PROTEINS, SIM, require_raw  # noqa: E402
from density_map import AA3, assign_voxels, load_run, residues  # noqa: E402
from faunus_io import read_topology, read_xyz  # noqa: E402

RAW = require_raw("residue_descriptors.py")
CAMPAIGN = "ion_binding"
CONDITIONS = [(-1, "0.05"), (-4, "0.005")]  # (valency, added salt M): both nominal I = 50 mM
I_M = 0.05  # ionic strength for the screening, mol/L
KAPPA = np.sqrt(8 * np.pi * L_BJERRUM * I_M * 6.02214076e-4)  # A^-1; 6.022e-4 = N_A per A^3 per M
DELTAS = (1.0, 2.0, 5.0)  # counting domains, A beyond contact
KEEP_WITHIN = 8.0  # voxels kept for the tessellation; > max(DELTAS)
PROBE = 2.0  # anion radius used as the probe for accessible areas, A
SPHERE_POINTS = 960  # points per site sphere for the areas


def model(protein, ph):
    """Site names, coordinates, diameters and charges of a protein's model at one pH (the same in
    every run of that protein and pH)."""
    rel = f"{protein}_WT_ph{ph}/single-{protein}_WT_ph{ph}-Cs0.01-anion4"
    atoms = read_topology(SIM / CAMPAIGN / rel / "topology.yaml")
    names, xyz = read_xyz(PROCESSED / CAMPAIGN / rel / "sdf_reference.xyz")
    sigma = {n: a["sigma"] for n, a in atoms.items()}
    charge = np.array([atoms[n]["charge"] if n in atoms else 0.0 for n in names])
    return names, xyz, sigma, charge


def label(name, number):
    return ("R" if name == "ARG" else "K") + str(number)


def basic_residues(names, charge):
    """(bead index, residue number, own sites, side-chain site) for every Arg and Lys."""
    for bead, number, own in residues(names):
        positive = [j for j in own if charge[j] > 0.5]
        if names[bead] in ("ARG", "LYS") and positive:
            yield bead, number, own, positive[0]


def potentials(protein, ph):
    names, xyz, _, charge = model(protein, ph)
    rows = []
    for bead, number, own, site in basic_residues(names, charge):
        r = np.linalg.norm(xyz - xyz[site], axis=1)
        # every charge except the evaluation site itself (own[0] is the side-chain site); a terminal
        # charge carried by the same residue is a separate group and is included
        keep = (r > 0.5) & (~np.isin(np.arange(len(names)), own[:1]))
        phi = float(np.sum(charge[keep] * np.exp(-KAPPA * r[keep]) / r[keep]) * L_BJERRUM)
        rows.append(
            dict(
                protein=protein,
                pH=ph,
                label=label(names[bead], number),
                res=names[bead],
                phi=phi,
                q_site=float(charge[site]),
                n_own_sites=len(own),
                n_pos_sites=int((charge[own] > 0.5).sum()),
                q_residue_total=float(charge[own].sum()),
            )
        )
    return pd.DataFrame(rows)


def sphere(n):
    """n nearly uniform unit vectors (Fibonacci sphere)."""
    i = np.arange(n) + 0.5
    polar = np.arccos(1 - 2 * i / n)
    azimuth = np.pi * (1 + 5**0.5) * i
    return np.c_[np.cos(azimuth) * np.sin(polar), np.sin(azimuth) * np.sin(polar), np.cos(polar)]


UNIT = sphere(SPHERE_POINTS)


def areas(protein, ph):
    """Probe-accessible area of the nearest charge site, the side-chain charge site and the bead."""
    names, xyz, sigma, charge = model(protein, ph)
    radius = np.array([sigma[n] / 2 + PROBE for n in names])

    def area(i):
        points = xyz[i] + radius[i] * UNIT
        blocked = np.zeros(len(points), bool)
        for j in range(len(names)):
            if j == i or np.linalg.norm(xyz[j] - xyz[i]) > radius[i] + radius[j]:
                continue
            blocked |= np.linalg.norm(points - xyz[j], axis=1) < radius[j]
        return 4 * np.pi * radius[i] ** 2 * (~blocked).mean()

    charge_sites = [j for j, n in enumerate(names) if n not in AA3 and charge[j] > 0.5]
    rows = []
    for bead, number, _, site in basic_residues(names, charge):
        nearest = min(charge_sites, key=lambda j: np.linalg.norm(xyz[j] - xyz[bead]))
        rows.append(
            dict(
                protein=protein,
                pH=ph,
                label=label(names[bead], number),
                area_nearest_site=area(nearest),
                area_sidechain_site=area(site),
                area_bead=area(bead),
                nearest_is_sidechain=bool(nearest == site),
            )
        )
    return pd.DataFrame(rows)


def populations(protein, ph, z, cs):
    rel = f"{protein}_WT_ph{ph}/single-{protein}_WT_ph{ph}-Cs{cs}-anion{abs(z)}"
    m = load_run(RAW / CAMPAIGN / rel, PROCESSED / CAMPAIGN / rel, SIM / CAMPAIGN / rel)
    if m is None:
        return None
    v = assign_voxels(m, KEEP_WITHIN, edge_delta=max(DELTAS))
    c_bulk, dV = m["c_bulk"], v["dV"]
    rows = []
    for bead, number, _ in residues(m["names"]):
        name = m["names"][bead]
        if name not in ("ARG", "LYS"):
            continue
        mine = v["residue"] == number
        row = dict(
            protein=protein,
            pH=ph,
            z=z,
            Cs_mM=float(cs) * 1000,
            label=label(name, number),
            res=name,
            r_lig=m["r_lig"],
            c_anion_A3=c_bulk,
            clipped_voxels=v["clipped"],
        )
        for delta in DELTAS:
            mask = mine & (v["beyond"] <= delta)
            volume = mask.sum() * dV
            n = float(v["g"][mask].sum() * dV * m["rho_box"])
            row[f"N_{delta:g}"] = n
            row[f"V_{delta:g}"] = volume
            row[f"G_{delta:g}"] = n - c_bulk * volume
        rows.append(row)
    return pd.DataFrame(rows)


def condition_stats(t, protein, ph, z):
    """Fit N_1 = a phi + b over all basic residues and summarise; adds the fit columns to t."""
    coef = np.polyfit(t.phi, t.N_1, 1)
    t["N_fitted"] = np.polyval(coef, t.phi)
    t["residual_fit_minus_obs"] = t.N_fitted - t.N_1
    t["fitted_negative"] = t.N_fitted < 0
    arg, lys = t[t.aa == "R"], t[t.aa == "K"]
    mean_all = t.N_1.mean()
    return dict(
        protein=protein,
        pH=ph,
        z=z,
        n_res=len(t),
        n_arg=len(arg),
        n_lys=len(lys),
        mean_N_arg=arg.N_1.mean(),
        mean_N_lys=lys.N_1.mean(),
        mean_N_all=mean_all,
        slope=coef[0],
        intercept=coef[1],
        spearman_phi=spearmanr(t.phi, t.N_1).statistic,
        spearman_area=spearmanr(t.area_sidechain_site, t.N_1).statistic,
        spearman_area_nearest_rule=spearmanr(t.area_nearest_site, t.N_1).statistic,
        phi_iqr=float(np.subtract(*np.percentile(t.phi, [75, 25]))),
        phi_min=t.phi.min(),
        phi_max=t.phi.max(),
        arg_below_fit=int((arg.residual_fit_minus_obs > 0).sum()),
        arg_mean_fit_minus_obs=arg.residual_fit_minus_obs.mean(),
        arg_deficit_pct=100 * arg.residual_fit_minus_obs.mean() / mean_all,
        n_fitted_negative=int(t.fitted_negative.sum()),
        clipped_voxels=int(t.clipped_voxels.iloc[0]),
    )


t0 = time.time()
print(f"kappa = {KAPPA:.6f} A^-1  ->  1/kappa = {1 / KAPPA:.2f} A\n")
PHI = pd.concat([potentials(p, ph) for p in PROTEINS for ph in PHS], ignore_index=True)
AREA = pd.concat([areas(p, ph) for p in PROTEINS for ph in PHS], ignore_index=True)
print(f"potentials + areas: {len(PHI)} residue-pH rows ({time.time() - t0:.0f} s)")

# the areas depend only on geometry, which is the same at every pH
spread = AREA.pivot_table(index=["protein", "label"], columns="pH", values="area_nearest_site")
print(f"accessible area, max spread across pH = {(spread.max(axis=1) - spread.min(axis=1)).max():.3e} A^2")
other = AREA[~AREA.nearest_is_sidechain]
print(
    f"residues whose nearest charge site is not the side-chain site: {len(other) // len(PHS)} per pH -> "
    + ", ".join(sorted(set(other.protein + " " + other.label)))
)

POP = []
for p in PROTEINS:
    for ph in PHS:
        for z, cs in CONDITIONS:
            r = populations(p, ph, z, cs)
            if r is None:
                print(f"  MISSING {p} pH{ph} z={z} Cs={cs}")
                continue
            POP.append(r)
    print(f"  {p:13s} done ({time.time() - t0:.0f} s)", flush=True)
POP = pd.concat(POP, ignore_index=True)

M = POP.merge(PHI.drop(columns=["res"]), on=["protein", "pH", "label"]).merge(
    AREA, on=["protein", "pH", "label"]
)
M["aa"] = M.label.str[0]
assert not M.duplicated(["protein", "pH", "z", "label"]).any(), "duplicate residue assignment"

tables, stats = [], []
for p in PROTEINS:
    for ph in PHS:
        for z, _ in CONDITIONS:
            t = M[(M.protein == p) & (M.pH == ph) & (M.z == z)].copy()
            stats.append(condition_stats(t, p, ph, z))
            tables.append(t)
T = pd.concat(tables, ignore_index=True)
T.to_csv(DERIVED / "residue_descriptors.csv", index=False)
S = pd.DataFrame(stats)
S.to_csv(DERIVED / "residue_descriptors_stats.csv", index=False)
pd.set_option("display.width", 250)
print("\ncondition-level statistics:")
print(S.round(4).to_string(index=False))
print(f"\nwrote residue_descriptors.csv ({len(T)} rows)")
