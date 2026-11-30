#!/usr/bin/env python3
"""Mean anion population per Arg and per Lys within 1 A beyond contact -> data/derived/residue_populations_fig5.csv

WT and all-Arg / all-Lys label-swap models at each protein's main pH; anion valency -1 and -4, all
seven salts. Method in analysis/density_map.py: the anion density map is assigned to residues by power
tessellation, and N = rho_box * sum(g dV) over the voxels within delta = 1 A beyond contact, a raw
population with nothing subtracted. `total` is the whole-protein population in the same domain; it
agrees with Faunus's directly counted population to within about 1-2 % (map discretisation).

Needs   the Zenodo density maps (raw/ion_binding*/*/sdf_anion.dx)
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DERIVED, MAIN_PH, PROCESSED, SALTS, SIM, require_raw  # noqa: E402
from density_map import assign_voxels, load_run, residues  # noqa: E402

RAW = require_raw("residue_populations_fig5.py")
DELTA = 1.0  # counting domain, A beyond contact
KEEP_WITHIN = 3.0  # voxels farther out are never needed here


def one(campaign, protein, ph, variant, z, cs):
    rel = f"{protein}_{variant}_ph{ph}/single-{protein}_{variant}_ph{ph}-Cs{cs}-anion{z}"
    m = load_run(RAW / campaign / rel, PROCESSED / campaign / rel, SIM / campaign / rel)
    if m is None:
        return None
    v = assign_voxels(m, KEEP_WITHIN)
    in_domain = v["beyond"] <= DELTA
    total = float(v["g"][in_domain].sum() * v["dV"] * m["rho_box"])
    per = {"ARG": [], "LYS": []}
    for bead, number, _ in residues(m["names"]):
        name = m["names"][bead]
        if name in per:
            mask = (v["residue"] == number) & in_domain
            per[name].append(float(v["g"][mask].sum() * v["dV"] * m["rho_box"]))
    return dict(
        protein=protein,
        pH=ph,
        variant=variant,
        z=-z,
        Cs_mM=float(cs) * 1000,
        I_mM=0.5 * float(cs) * z * (z + 1) * 1000,
        total=total,
        n_ARG=len(per["ARG"]),
        n_LYS=len(per["LYS"]),
        arg=np.mean(per["ARG"]) if per["ARG"] else np.nan,
        lys=np.mean(per["LYS"]) if per["LYS"] else np.nan,
    )


t0 = time.time()
rows = []
for protein in ("lysozyme", "ribonuclease", "acgn"):
    for variant in ("WT", "ARG", "LYS"):
        campaign = "ion_binding" if variant == "WT" else "ion_binding_labelswap"
        for z in (1, 4):
            for cs in SALTS:
                row = one(campaign, protein, MAIN_PH[protein], variant, z, cs)
                if row:
                    rows.append(row)
        print(f"{protein:13s} {variant}: done ({time.time() - t0:.0f} s)", flush=True)

table = pd.DataFrame(rows)
table.to_csv(DERIVED / "residue_populations_fig5.csv", index=False)
print(f"residue_populations_fig5.csv: {len(table)} rows")
