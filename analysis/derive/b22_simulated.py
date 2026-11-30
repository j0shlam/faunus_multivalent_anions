#!/usr/bin/env python3
"""Reduced second virial coefficients b2* of every WT PMF -> data/derived/b22_simulated.csv

    b2* = 1 + (3/sigma^3) integral (1 - exp(-w(r))) r^2 dr,   sigma = first sampled separation

w(r) is shifted so its mean over the outermost 15 % of sampled separations is zero. b2_lo / b2_hi
are the lowest and highest b2* over three references (outermost 20, 15 and 10 %): a sensitivity to
the reference, not a statistical error (each condition has one PMF). Points with |b2*| > 200 are dropped as unconverged.
I_counts_M is the ionic strength of the ions actually in the box,
0.5 (N_cation + z^2 N_anion) / (N_A V) with V = 100 x 100 x 400 A^3; Zp_assigned is the net protein
charge (sum of site charges in the topology).

Reads   simulations/pmf/*/{input,topology}.yaml, data/processed/pmf/*/pmf.csv
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import SIM, PROCESSED, DERIVED, PROTEINS, PHS, SALTS
from faunus_io import load_yaml, read_topology, read_xyz

NA = 6.02214076e23
QSET = [0.80, 0.85, 0.90]
BLOWN = 200.0


def b2star(cv, w, Q):
    r = np.asarray(cv, float)
    ww = np.asarray(w, float)
    if len(r) < 5:
        return np.nan
    ref = ww[r >= np.quantile(r, Q)]
    if len(ref) == 0:
        return np.nan
    ww = ww - ref.mean()
    sigma = r[0]
    return 1.0 + 3.0 / sigma**3 * np.trapezoid((1.0 - np.exp(-ww)) * r**2, r)


def ions_and_volume(inp):
    """Number of cations and anions and the cell volume (litres) of a PMF input."""
    count = {b["molecule"]: int(b["N"]) for b in inp["system"]["blocks"]}
    a, b, c = (float(v) for v in inp["system"]["cell"])
    return count["cations"], count["anions"], a * b * c * 1e-27


def net_charge(run, inp):
    """Net protein charge: the sum of the site charges of one protein's model."""
    charge = {name: atom["charge"] for name, atom in read_topology(run / "topology.yaml").items()}
    structure = next(m["from_structure"] for m in inp["molecules"] if m["name"] == "protein0")
    names, _ = read_xyz(run / structure)
    return sum(charge.get(n, 0.0) for n in names)


rows = []
for p in PROTEINS:
    for ph in PHS:
        for z in (1, 2, 3, 4):
            for cs in SALTS:
                rel = f"{p}_WT_ph{ph}/pmf-{p}_WT_ph{ph}-Cs{cs}-anion{z}"
                pm = pd.read_csv(PROCESSED / "pmf" / rel / "pmf.csv").sort_values("cv")
                vals = [b2star(pm.cv, pm.pmf_kT, Q) for Q in QSET]
                vals = [v for v in vals if v == v and abs(v) <= BLOWN]
                b = b2star(pm.cv, pm.pmf_kT, 0.85)
                if not vals or not (b == b and abs(b) <= BLOWN):
                    continue
                inp = load_yaml(SIM / "pmf" / rel / "input.yaml")
                ncat, nan, vol_l = ions_and_volume(inp)
                rows.append(
                    dict(
                        protein=p,
                        variant="WT",
                        pH=ph,
                        anion_valency=z,
                        Cs_nominal_M=float(cs),
                        b2=b,
                        b2_lo=min(vals),
                        b2_hi=max(vals),
                        I_counts_M=round(0.5 * (ncat + nan * z**2) / (NA * vol_l), 4),
                        Zp_assigned=round(net_charge(SIM / "pmf" / rel, inp), 2),
                    )
                )
D = pd.DataFrame(rows).sort_values(["protein", "pH", "variant", "anion_valency", "I_counts_M"])
D.to_csv(DERIVED / "b22_simulated.csv", index=False)
print(f"b22_simulated.csv: {len(D)} conditions")
