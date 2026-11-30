#!/usr/bin/env python3
"""Mean anion population per Arg and per Lys for all 252 WT conditions -> data/derived/residue_populations_all.csv

Same estimator as residue_populations_fig5.py (delta = 1 A, power-tessellation assignment, method in
analysis/density_map.py), for every pH, valency and salt. Feeds the SI figure
figS_residue_populations_all.

Needs   the Zenodo density maps (raw/ion_binding/*/sdf_anion.dx)
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DERIVED, PHS, PROCESSED, PROTEINS, SALTS, SIM, require_raw  # noqa: E402
from density_map import assign_voxels, load_run, residues  # noqa: E402

RAW = require_raw("residue_populations_all.py")
CAMPAIGN = "ion_binding"
DELTA = 1.0  # counting domain, A beyond contact
KEEP_WITHIN = 3.0  # voxels farther out are never needed here


def one(protein, ph, z, cs):
    rel = f"{protein}_WT_ph{ph}/single-{protein}_WT_ph{ph}-Cs{cs}-anion{z}"
    m = load_run(RAW / CAMPAIGN / rel, PROCESSED / CAMPAIGN / rel, SIM / CAMPAIGN / rel)
    if m is None:
        return None
    v = assign_voxels(m, KEEP_WITHIN)
    in_domain = v["beyond"] <= DELTA
    per = {"ARG": [], "LYS": []}
    for bead, number, _ in residues(m["names"]):
        name = m["names"][bead]
        if name in per:
            mask = (v["residue"] == number) & in_domain
            per[name].append(float(v["g"][mask].sum() * v["dV"] * m["rho_box"]))
    return dict(
        protein=protein,
        pH=ph,
        z=-z,
        Cs_mM=float(cs) * 1000,
        I_mM=0.5 * float(cs) * z * (z + 1) * 1000,
        arg=np.mean(per["ARG"]),
        lys=np.mean(per["LYS"]),
    )


rows = []
for protein in PROTEINS:
    for ph in PHS:
        for z in (1, 2, 3, 4):
            for cs in SALTS:
                row = one(protein, ph, z, cs)
                if row:
                    rows.append(row)
        print(f"  {protein} pH{ph}: done", flush=True)

table = pd.DataFrame(rows)
table.to_csv(DERIVED / "residue_populations_all.csv", index=False)
print(f"residue_populations_all.csv: {len(table)} rows")
