#!/usr/bin/env python3
"""Ion excess Gamma(delta), raw ion counts and net enclosed charge Z_enc(delta) -> data/derived/ion_excess.csv

All 252 WT ion-binding runs, at delta = 1, 5, 12 and 30 A beyond protein-ion contact.

    Z_enc(delta) = Z_p + <N_+(delta)> - |z| <N_-(delta)>                      cations monovalent
    <N_s(delta)> = Gamma_s(delta) + c_s V(delta)

Faunus stores the excess Gamma(delta) = <N(delta)> - c Vol(D(delta)), where the domain D(delta) is the
union of balls of radius sigma_i/2 + r_lig + delta around the protein sites, i.e. it INCLUDES the
protein's excluded volume. So V(delta) = V_excl + [UB(r_lig + delta) - UB(r_lig)], with UB the
union-of-balls volume computed here on a grid and V_excl Faunus's recorded excluded volume (they agree
to 0.00 %). c_s is each run's own bulk number density (output.yaml). identity_resid checks
Z_enc = Z_p + Q_ion + V (c_+ - |z| c_-) and is ~0.

Also writes ion_excess_geometry_check.csv (each protein's model geometry is identical at pH 5, 7 and
9, so one set of volumes serves every pH) and ion_excess_missing.csv (conditions excluded, with the
reason; empty for the published set).

Reads   simulations/ion_binding/*, data/processed/ion_binding/*, data/processed/ion_binding/manifest.csv
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd


from common import SIM, PROCESSED, DERIVED
from faunus_io import load_yaml, read_topology, read_xyz

RES = PROCESSED / "ion_binding"
OUT = DERIVED


def _run0(stem):
    """a representative run of this protein and pH; topology and structure are identical across salt"""
    return SIM / "ion_binding" / stem / f"single-{stem}-Cs0.01-anion4"


PROTS = [("lysozyme", "Lysozyme"), ("ribonuclease", "RNase A"), ("acgn", r"$\alpha$-Cgn")]
MAIN_PH = {"lysozyme": 7, "ribonuclease": 5, "acgn": 5}
PHS = [5, 7, 9]
ZS = [1, 2, 3, 4]
CSS = ["0.001", "0.002", "0.005", "0.01", "0.02", "0.04", "0.05"]
DELTAS = [1.0, 5.0, 12.0, 30.0]  # every counting distance used in the manuscript and SI

ap = argparse.ArgumentParser()
ap.add_argument("--grid", type=float, default=0.5, help="union-of-balls grid spacing (A)")
args = ap.parse_args()


def geometry(stem):
    """Site radii (sigma/2) and coordinates of one protein model."""
    sigma = {name: atom["sigma"] for name, atom in read_topology(_run0(stem) / "topology.yaml").items()}
    names, xyz = read_xyz(_run0(stem) / f"{stem}.xyz")
    return np.array([sigma[n] / 2.0 for n in names]), xyz


def union_of_balls(xyz, radii, inflate, h):
    R = radii + inflate
    R2 = R**2
    mx = R.max()
    lo = xyz.min(0) - mx - h
    hi = xyz.max(0) + mx + h
    gx = np.arange(lo[0], hi[0], h)
    gy = np.arange(lo[1], hi[1], h)
    gz = np.arange(lo[2], hi[2], h)
    vol = 0.0
    cell = h**3
    for zz in gz:
        GX, GY = np.meshgrid(gx, gy, indexing="ij")
        ins = np.zeros(GX.shape, bool)
        for (ax, ay, az), r2 in zip(xyz, R2):
            ins |= (GX - ax) ** 2 + (GY - ay) ** 2 + (zz - az) ** 2 <= r2
        vol += ins.sum() * cell
    return vol


def run_meta(run):
    y = load_yaml(run / "output.yaml")
    pi = [a["preferential_interaction"] for a in y["analysis"] if "preferential_interaction" in a]
    mp = [a["multipole"] for a in y["analysis"] if "multipole" in a]
    return dict(
        c_an=pi[0]["concentration/Å⁻³"]["mean"],
        c_cat=pi[1]["concentration/Å⁻³"]["mean"],
        V_excl=float(pi[0]["excluded_volume/Å³"]),
        r_lig=float(pi[0]["ligand_radius/Å"]),
        Z_p=float(mp[0]["charge"]["mean"]),
        n_samples=int(pi[0]["num_samples"]),
    )


def profile(run, species, deltas):
    g = pd.read_csv(run / f"gamma_{species}.csv")
    d = g.iloc[:, 0].values
    val = g.iloc[:, 1].values
    err = g.iloc[:, 2].values
    out = {}
    for x in deltas:
        i = int(np.argmin(np.abs(d - x)))
        out[x] = (float(val[i]), float(err[i]), float(d[i]))
    return out


# ---------------- domain volumes (one set per protein; pH-independence verified) ----------------
print(f"union-of-balls grid h = {args.grid} A")
VOL, VCHK = {}, []
for prot, _ in PROTS:
    per_ph = {}
    for ph in PHS:
        radii, xyz = geometry(f"{prot}_WT_ph{ph}")
        per_ph[ph] = (radii, xyz)
    ref_r, ref_x = per_ph[MAIN_PH[prot]]
    for ph in PHS:
        r2, x2 = per_ph[ph]
        VCHK.append(
            dict(
                protein=prot,
                pH=ph,
                max_coord_shift=float(np.abs(x2 - ref_x).max()),
                max_radius_shift=float(np.abs(r2 - ref_r).max()),
            )
        )
    rl = 2.0
    ub0 = union_of_balls(ref_x, ref_r, rl, args.grid)
    VOL[prot] = {"ub0": ub0}
    for dl in DELTAS:
        VOL[prot][dl] = union_of_balls(ref_x, ref_r, rl + dl, args.grid) - ub0
    print(
        f"  {prot:13s} UB(r_lig) = {ub0:9.1f}   shell 5/12/30 = "
        + " / ".join(f"{VOL[prot][d]:.0f}" for d in DELTAS)
    )
CHK = pd.DataFrame(VCHK)
print(
    "pH-independence of the geometry: max coordinate shift = "
    f"{CHK.max_coord_shift.max():.3g} A, max radius shift = {CHK.max_radius_shift.max():.3g} A"
)

summ = pd.read_csv(RES / "manifest.csv")  # gamma_usable: set at run generation (setup_runs.py)

# ---------------- per-condition reconstruction ----------------
rows, missing = [], []
for prot, _ in PROTS:
    for ph in PHS:
        for z in ZS:
            for cs in CSS:
                run = RES / f"{prot}_WT_ph{ph}" / f"single-{prot}_WT_ph{ph}-Cs{cs}-anion{z}"
                if not (run / "gamma_anion.csv").is_file() or not (run / "gamma_cation.csv").is_file():
                    missing.append(dict(protein=prot, pH=ph, z=-z, Cs_M=float(cs), reason="no gamma profile"))
                    continue
                m = run_meta(run)
                if abs(m["V_excl"] - VOL[prot]["ub0"]) / m["V_excl"] > 0.01:
                    missing.append(
                        dict(
                            protein=prot,
                            pH=ph,
                            z=-z,
                            Cs_M=float(cs),
                            reason=f"V_excl mismatch {m['V_excl']:.0f} vs {VOL[prot]['ub0']:.0f}",
                        )
                    )
                    continue
                pa = profile(run, "anion", DELTAS)
                pc = profile(run, "cation", DELTAS)
                srow = summ[
                    (summ.protein == prot)
                    & (summ.variant == "WT")
                    & (summ.ph == ph)
                    & np.isclose(summ.Cs, float(cs))
                    & (summ.z == z)
                ]
                usable = str(srow.gamma_usable.iloc[0]) if len(srow) else "unknown"
                r = dict(
                    protein=prot,
                    pH=ph,
                    z=-z,
                    Cs_M=float(cs),
                    Cs_mM=float(cs) * 1000,
                    I_nominal_mM=0.5 * float(cs) * z * (z + 1) * 1000,
                    Z_p=m["Z_p"],
                    c_anion_A3=m["c_an"],
                    c_cation_A3=m["c_cat"],
                    V_excl_A3=m["V_excl"],
                    r_lig_A=m["r_lig"],
                    n_samples=m["n_samples"],
                    gamma_usable=usable,
                )
                for dl in DELTAS:
                    ga, ea, da = pa[dl]
                    gc, ec, dc_ = pc[dl]
                    V = m["V_excl"] + VOL[prot][dl]
                    Na = ga + m["c_an"] * V
                    Nc = gc + m["c_cat"] * V
                    Q_ion = gc - z * ga
                    zenc = m["Z_p"] + Nc - z * Na
                    corr = V * (m["c_cat"] - z * m["c_an"])
                    r.update(
                        {
                            f"delta_actual_{dl:g}": da,
                            f"V_domain_{dl:g}_A3": V,
                            f"V_shell_{dl:g}_A3": VOL[prot][dl],
                            f"gamma_anion_{dl:g}": ga,
                            f"gamma_anion_err_{dl:g}": ea,
                            f"gamma_cation_{dl:g}": gc,
                            f"gamma_cation_err_{dl:g}": ec,
                            f"N_anion_{dl:g}": Na,
                            f"N_cation_{dl:g}": Nc,
                            f"Q_ion_{dl:g}": Q_ion,
                            f"Z_enc_{dl:g}": zenc,
                            f"bulk_corr_{dl:g}": corr,
                            f"Z_enc_err_{dl:g}": float(np.hypot(ec, z * ea)),
                            f"identity_resid_{dl:g}": zenc - (m["Z_p"] + Q_ion + corr),
                        }
                    )
                rows.append(r)
D = pd.DataFrame(rows)
D.to_csv(OUT / "ion_excess.csv", index=False)
pd.DataFrame(missing).to_csv(OUT / "ion_excess_missing.csv", index=False)
CHK.to_csv(OUT / "ion_excess_geometry_check.csv", index=False)
print(
    f"\nconditions reconstructed: {len(D)} of {len(PROTS)*len(PHS)*len(ZS)*len(CSS)}; missing {len(missing)}"
)
print(
    "identity Z_enc = Z_p + Q_ion + V(c_+ - |z|c_-) : max |residual| = "
    f"{max(D[f'identity_resid_{d:g}'].abs().max() for d in DELTAS):.2e} e"
)
for dl in DELTAS:
    c = D[f"bulk_corr_{dl:g}"]
    print(
        f"  bulk-charge correction at {dl:g} A: mean {c.mean():+.4f}, range {c.min():+.4f} to {c.max():+.4f} e"
    )
print("\nconvergence flags:", dict(D.gamma_usable.value_counts()))
