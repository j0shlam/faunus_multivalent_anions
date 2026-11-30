#!/usr/bin/env python3
"""Arg vs Lys crystallographic B-factors across the PDB survey -> data/derived/bfactor_*.csv

B = mean raw B-factor of the charged N atoms (Arg NE/NH1/NH2, Lys NZ), z-normalised within each
structure over its Arg and Lys residues (structures with >= 6 and nonzero spread). RSA from FreeSASA
with the Tien et al. 2013 maxima.
  * bfactor_effects.csv: the Lys - Arg difference in z-normalised B at matched exposure, three ways:
    pooled OLS (naive residue-level SE), within-protein fixed effects with a 95 % interval from a
    protein-level bootstrap (400 resamples of structures, seed 0; used in Figure 8), and the
    protein-weighted mean gap.
  * bfactor_perprotein.csv: per-structure Arg and Lys means.
  * bfactor_binned.csv: mean z-B per RSA bin for Arg and Lys.
The quantity is normalised crystallographic B, which mixes dynamics with static disorder and
refinement; the simulated proteins are rigid.

Reads   data/pdb_survey/pdb_survey_residues.csv
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import apply_pub_style

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import SURVEY, DERIVED

OUT = DERIVED
ARGC, LYSC = "#d62728", "#0072B2"
FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD = 10, 8.5, 8, 11, 10
PCOL = {"2CDS": "#117733", "5RSA": "#882255", "2CGA": "#CC8800"}
PNAME = {"2CDS": "lysozyme", "5RSA": "RNase A", "2CGA": r"$\alpha$-Cgn"}

# ---- load complete Arg/Lys residues with B and RSA; z-normalize within structure ----
d = pd.read_csv(SURVEY / "pdb_survey_residues.csv", usecols=["pdb", "residue", "rsa", "bfac_N", "complete"])
d = d[(d.complete == 1) & d.bfac_N.notna() & d.residue.isin(["ARG", "LYS"])].copy()
parts, perp = [], []
for pid, g in d.groupby("pdb"):
    b = g.bfac_N.values
    if len(g) < 6 or b.std() == 0:
        continue
    sub = g[["residue", "rsa"]].copy()
    sub["pid"] = pid
    sub["z"] = (g.bfac_N.values - b.mean()) / b.std()
    parts.append(sub)
    a = sub[sub.residue == "ARG"]
    lys = sub[sub.residue == "LYS"]
    if len(a) >= 3 and len(lys) >= 3:
        perp.append(
            dict(
                pid=pid,
                n_arg=len(a),
                n_lys=len(lys),
                arg_zB=a.z.mean(),
                lys_zB=lys.z.mean(),
                dz_arg_minus_lys=a.z.mean() - lys.z.mean(),
                rsa_gap_lys_minus_arg=lys.rsa.mean() - a.rsa.mean(),
            )
        )
R = pd.concat(parts, ignore_index=True)
R["is_lys"] = (R.residue == "LYS").astype(float)
PP = pd.DataFrame(perp).set_index("pid")
PP.reset_index().to_csv(OUT / "bfactor_perprotein.csv", index=False)

# ---- pooled OLS (reproduce) ----
X = np.column_stack([np.ones(len(R)), R.rsa, R.is_lys])
z = R.z.values
beta, *_ = np.linalg.lstsq(X, z, rcond=None)
rr = z - X @ beta
se = np.sqrt(np.diag(np.linalg.inv(X.T @ X) * (rr @ rr) / (len(z) - 3)))
# ---- within-protein FE (pre-demean once) ----
for c in ["z", "rsa", "is_lys"]:
    R[c + "_dm"] = R[c] - R.groupby("pid")[c].transform("mean")
Xw = np.column_stack([R.rsa_dm, R.is_lys_dm])
bw, *_ = np.linalg.lstsq(Xw, R.z_dm.values, rcond=None)
# ---- protein-level bootstrap of the within-FE is_lys coeff (rows already demeaned per protein) ----
idx = {p: R.index[R.pid == p].to_numpy() for p in R.pid.unique()}
pids = np.array(list(idx.keys()))
rng = np.random.default_rng(0)
zdm = R.z_dm.values
rdm = R.rsa_dm.values
ldm = R.is_lys_dm.values
bs = []
for _ in range(400):
    samp = rng.choice(pids, len(pids), replace=True)
    rows = np.concatenate([idx[p] for p in samp])
    Xb = np.column_stack([rdm[rows], ldm[rows]])
    bb, *_ = np.linalg.lstsq(Xb, zdm[rows], rcond=None)
    bs.append(bb[1])
bs = np.array(bs)
ci = (np.percentile(bs, 2.5), np.percentile(bs, 97.5))
pct = {
    pid: 100 * (PP.dz_arg_minus_lys < PP.loc[pid, "dz_arg_minus_lys"]).mean()
    for pid in PCOL
    if pid in PP.index
}
eff = pd.DataFrame(
    [
        dict(
            estimand="pooled OLS is_lys (residue-weighted, matched-exposure)",
            estimate=round(beta[2], 4),
            ci_lo="",
            ci_hi="",
            se=round(se[2], 4),
            method="naive residue-level OLS SE (NOT hierarchical)",
            n_residues=len(R),
            n_proteins=R.pid.nunique(),
        ),
        dict(
            estimand="within-protein FE is_lys (matched-exposure)",
            estimate=round(bw[1], 4),
            ci_lo=round(ci[0], 4),
            ci_hi=round(ci[1], 4),
            se=round(bs.std(), 4),
            method="protein-level bootstrap (400x), rows demeaned within structure",
            n_residues=len(R),
            n_proteins=len(pids),
        ),
        dict(
            estimand="protein-weighted mean (Lys-Arg) z gap",
            estimate=round(-PP.dz_arg_minus_lys.mean(), 4),
            ci_lo="",
            ci_hi="",
            se="",
            method=f"Lys>Arg in {100*(PP.dz_arg_minus_lys<0).mean():.0f}% of proteins",
            n_residues=len(R),
            n_proteins=len(PP),
        ),
    ]
)
eff.to_csv(OUT / "bfactor_effects.csv", index=False)
# counts reconciliation
Path(OUT / "bfactor_counts.md").write_text(
    "# Population reconciliation\n"
    "- 190,663 = all Arg/Lys residue rows in the survey (8728 PDB entries).\n"
    "- 180,834 = complete-case Arg/Lys (side chain fully modelled) — the accessibility population.\n"
    f"- {len(R)} = complete-case Arg/Lys with a real charged-N B-factor in structures with >=6 Arg+Lys (sd>0) — the joint B-factor+RSA population ({R.pid.nunique()} structures).\n"
    f"- {len(PP)} proteins have >=3 complete Arg AND >=3 complete Lys (per-protein gap population; one fewer than the survey's protein table because 1M1S has no spread in B and is dropped by the sd > 0 rule).\n"
)

# ---- binned z-B vs RSA (adequately-sampled range) ----
edges = np.array([0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.55, 0.8])
ctr = 0.5 * (edges[:-1] + edges[1:])
binrows = []
for res_, col in (("ARG", ARGC), ("LYS", LYSC)):
    m = R.residue == res_
    for i in range(len(edges) - 1):
        sel = m & (R.rsa >= edges[i]) & (R.rsa < edges[i + 1])
        if sel.sum():
            binrows.append(
                dict(
                    residue=res_,
                    rsa_lo=edges[i],
                    rsa_hi=edges[i + 1],
                    rsa_ctr=ctr[i],
                    n=int(sel.sum()),
                    mean_zB=R.z[sel].mean(),
                    se=R.z[sel].std() / sel.sum() ** 0.5,
                )
            )
BIN = pd.DataFrame(binrows)
BIN.to_csv(OUT / "bfactor_binned.csv", index=False)
print("wrote bfactor_effects.csv, bfactor_perprotein.csv, bfactor_binned.csv")
