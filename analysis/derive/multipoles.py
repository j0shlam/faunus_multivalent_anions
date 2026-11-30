#!/usr/bin/env python3
"""Mean protein-protein multipole energies against separation -> data/derived/multipoles.csv

Faunus's MultipoleDistribution writes, for each umbrella window, the mean of each multipole term in
2 A bins of the mass-centre separation R. Windows are pooled and each term averaged per R bin
(window means, no reweighting), then converted from kJ/mol to k_BT (2.4789 kJ/mol).

  Uqmu       monopole-dipole           (Faunus column `id`)
  Umumu      dipole-dipole             (`dd`)
  UqTheta    monopole-quadrupole       (`iq`)
  tot        truncated multipole sum   (`tot`)
  exact      direct Coulomb energy between the two proteins' charges (`exact`)
  trunc_abs  |tot - exact|, a diagnostic of the truncation, not an uncertainty

Mean energies over sampled configurations, not free-energy contributions. Known gap: three alpha-Cgn
runs at 50 mM (pH 5 z = -3, pH 5 z = -4, pH 9 z = -4) lack multipole output in 6, 5 and 4 windows,
which leaves one empty R bin (pH 9, z = -4).

Reads   data/processed/pmf/*/multipole_dist_by_window.csv
"""

import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import PROCESSED, DERIVED, PROTEINS, PHS, SALTS, KT_KJMOL, pool_multipoles

rows = []
NZERO = 0
for p in PROTEINS:
    for ph in PHS:
        for z in (1, 2, 3, 4):
            for cs in SALTS:
                run = PROCESSED / "pmf" / f"{p}_WT_ph{ph}" / f"pmf-{p}_WT_ph{ph}-Cs{cs}-anion{z}"
                if not (run / "multipole_dist_by_window.csv").is_file():
                    continue
                d, nz = pool_multipoles(run)
                NZERO += nz
                for c in ("id", "dd", "iq", "tot", "exact"):
                    d[c] /= KT_KJMOL
                for _, r in d.sort_values("R").iterrows():
                    rows.append(
                        dict(
                            protein=p,
                            pH=ph,
                            Cs_nominal_M=float(cs),
                            anion_valency=-z,
                            R=r.R,
                            Uqmu_kT=round(r.id, 4),
                            Umumu_kT=round(r.dd, 4),
                            UqTheta_kT=round(r.iq, 4),
                            tot_kT=round(r.tot, 4),
                            exact_kT=round(r.exact, 4),
                            trunc_abs_kT=round(abs(r.tot - r.exact), 4),
                        )
                    )
D = pd.DataFrame(rows)
D.to_csv(DERIVED / "multipoles.csv", index=False)
print(f"bins with no histogram samples in any window (plain mean used): {NZERO}")
print(
    f"multipoles.csv: {len(D)} rows, {D.groupby(['protein','pH','Cs_nominal_M','anion_valency']).ngroups} conditions"
)
