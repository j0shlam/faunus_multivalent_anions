#!/usr/bin/env python3
"""Figure 8: Arg and Lys accessibility and crystallographic B-factors, the three proteins and the PDB.

A-C  atomistic RSA of every Arg and Lys in 2CDS, 5RSA and 2CGA, with group means.
D    distribution over the PDB survey of mean RSA(Arg) - mean RSA(Lys) per structure; the three
     proteins and percentiles marked.
E    distribution of the within-structure Arg - Lys difference in z-normalised B-factor.
F    z-normalised B-factor against RSA for Arg and Lys at matched exposure; error bars from a
     bootstrap over structures (seed 0), and the within-protein Lys - Arg difference.
RSA from FreeSASA with the Tien et al. 2013 maxima; B = mean raw B of the charged N atoms,
z-normalised within each structure.

Reads   data/pdb_survey/pdb_survey_{residues,proteins}.csv, data/derived/bfactor_effects.csv
Writes  figures/main/fig8_pdb_survey.{pdf,png}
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
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import SURVEY, DERIVED, FIG_MAIN

OUT = FIG_MAIN
ARGC, LYSC = "#d62728", "#0072B2"
PCOL = {"2CDS": "#117733", "5RSA": "#882255", "2CGA": "#EE7733"}  # green / purple / vivid orange
PNAME = {"2CDS": "Lysozyme", "5RSA": "RNase A", "2CGA": r"$\alpha$-Cgn"}
FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD = 10, 8.5, 8, 11, 9.5
COND = [("Lysozyme", "2CDS"), ("RNase A", "5RSA"), (r"$\alpha$-Cgn", "2CGA")]

# ---- atomic RSA (survey residues) ----
resid = pd.read_csv(
    SURVEY / "pdb_survey_residues.csv", usecols=["pdb", "residue", "rsa", "bfac_N", "complete"]
)
resid["pdbU"] = resid.pdb.str.upper()
rsa3 = resid[(resid.complete == 1) & resid.residue.isin(["ARG", "LYS"])]
# ---- per-protein RSA distribution (panel D) ----
prot = pd.read_csv(SURVEY / "pdb_survey_proteins.csv")
prot["pdbU"] = prot.pdb.str.upper()
# ---- B-factor: z within structure; per-protein gap (panel E); bins (panel F) ----
d = resid[(resid.complete == 1) & resid.bfac_N.notna() & resid.residue.isin(["ARG", "LYS"])].copy()
parts, perp = [], []
for pid, g in d.groupby("pdb"):
    b = g.bfac_N.values
    if len(g) < 6 or b.std() == 0:
        continue
    sub = g[["residue", "rsa"]].copy()
    sub["pid"] = pid
    sub["z"] = (b - b.mean()) / b.std()
    parts.append(sub)
    a = sub[sub.residue == "ARG"]
    lys = sub[sub.residue == "LYS"]
    if len(a) >= 3 and len(lys) >= 3:
        perp.append(dict(pid=pid, dz=a.z.mean() - lys.z.mean()))
R = pd.concat(parts, ignore_index=True)
PP = pd.DataFrame(perp).set_index("pid")
eff = pd.read_csv(DERIVED / "bfactor_effects.csv")
PKEY = {"Lysozyme": "lysozyme", "RNase A": "ribonuclease", r"$\alpha$-Cgn": "acgn"}
wfe = eff[eff.estimand.str.startswith("within-protein FE")].iloc[0]
COEF, CLO, CHI = float(wfe.estimate), float(wfe.ci_lo), float(wfe.ci_hi)

# ---- panel F bins with PROTEIN-CLUSTERED bootstrap SE (per-pid sufficient stats) ----
edges = np.array([0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.55, 0.8])
ctr = 0.5 * (edges[:-1] + edges[1:])
R["bin"] = np.digitize(R.rsa, edges) - 1
R = R[(R.bin >= 0) & (R.bin < len(ctr))]
pids = R.pid.unique()
pidx = {p: i for i, p in enumerate(pids)}
nb, nt = len(ctr), 2
tmap = {"ARG": 0, "LYS": 1}
S = np.zeros((len(pids), nb, nt))
N = np.zeros((len(pids), nb, nt))
for pid, sub in R.groupby("pid"):
    i = pidx[pid]
    for _, r in sub.iterrows():
        S[i, int(r.bin), tmap[r.residue]] += r.z
        N[i, int(r.bin), tmap[r.residue]] += 1
mean_obs = S.sum(0) / np.where(N.sum(0) == 0, np.nan, N.sum(0))
rng = np.random.default_rng(0)
B = 300
boot = np.full((B, nb, nt), np.nan)
for k in range(B):
    s = rng.integers(0, len(pids), len(pids))
    ss = S[s].sum(0)
    nn = N[s].sum(0)
    boot[k] = ss / np.where(nn == 0, np.nan, nn)
se_bin = np.nanstd(boot, axis=0)
ntot = N.sum(0)

fig = plt.figure(figsize=(183 * MM, 62 * MM))
gs = fig.add_gridspec(1, 3, wspace=0.30, left=0.075, right=0.985, top=0.90, bottom=0.175)


def dist_panel(ax, values, valmap, xlabel, letter, title, poplab, force_right=()):
    remove_spines(ax)
    ax.hist(values, bins=55, color="0.82", edgecolor="0.65", linewidth=0.3)
    ax.axvline(0, color="0.5", lw=0.7, ls="--")
    ymax = ax.get_ylim()[1]
    yh = {"2CDS": 0.97, "5RSA": 0.80, "2CGA": 0.63}
    span = values.max() - values.min()
    for pid in PCOL:
        if pid not in valmap:
            continue
        v = valmap[pid]
        pct = 100 * (values < v).mean()
        right = (v >= 0) or (pid in force_right)
        ax.axvline(v, color=PCOL[pid], lw=2.2)
        ax.text(
            v + (0.01 if right else -0.01) * span,
            ymax * yh[pid],
            f"{PNAME[pid]}\n{pct:.0f}th",
            color=PCOL[pid],
            fontsize=FS_LEG - 1.5,
            ha="left" if right else "right",
            va="top",
            fontweight="bold",
        )
    ax.set_xlabel(xlabel, fontsize=FS_AXIS)
    ax.set_ylabel(poplab, fontsize=FS_AXIS)
    ax.tick_params(labelsize=FS_TICK)
    ax.text(0.0, 1.03, letter, transform=ax.transAxes, fontsize=FS_LETTER, fontweight="bold", va="bottom")
    ax.text(0.5, 1.03, title, transform=ax.transAxes, fontsize=FS_HEAD - 1, ha="center", va="bottom")


# ---- D: accessibility PDB ----
aD = fig.add_subplot(gs[0, 0])
dist_panel(
    aD,
    prot.d_rsa.values,
    {p: prot[prot.pdbU == p].d_rsa.iloc[0] for p in PCOL if (prot.pdbU == p).any()},
    r"mean RSA(Arg) $-$ RSA(Lys)",
    "A",
    "accessibility (PDB)",
    f"proteins (n={len(prot)})",
)
# ---- E: B-factor PDB ----
aE = fig.add_subplot(gs[0, 1])
dist_panel(
    aE,
    PP.dz.values,
    {p: PP.loc[p, "dz"] for p in PCOL if p in PP.index},
    r"Arg $-$ Lys normalised B ($z$)",
    "B",
    "B-factor (PDB)",
    f"proteins (n={len(PP)})",
    force_right=("2CGA",),
)
# ---- F: matched exposure ----
aF = fig.add_subplot(gs[0, 2])
remove_spines(aF)
for rt, col, lab in [("ARG", ARGC, "Arg"), ("LYS", LYSC, "Lys")]:
    ti = tmap[rt]
    ok = ntot[:, ti] >= 20
    aF.errorbar(
        ctr[ok],
        mean_obs[ok, ti],
        yerr=1.96 * se_bin[ok, ti],
        marker="o",
        ms=2.2,
        lw=1.2,
        color=col,
        capsize=3,
        capthick=1.1,
        elinewidth=1.1,
        label=lab,
        zorder=3,
    )
print("panel F 95% CI half-widths (z):  Arg", np.round(1.96 * se_bin[ntot[:, 0] >= 20, 0], 3).tolist())
print("                                 Lys", np.round(1.96 * se_bin[ntot[:, 1] >= 20, 1], 3).tolist())
aF.set_xlabel("relative SASA", fontsize=FS_AXIS)
aF.set_ylabel(r"normalised B ($z$)", fontsize=FS_AXIS)
aF.tick_params(labelsize=FS_TICK)
aF.legend(fontsize=FS_LEG, frameon=False, loc="upper left")
aF.text(
    0.96,
    0.05,
    f"Adjusted Lys $-$ Arg:\n+{COEF:.2f} [{CLO:.2f}, {CHI:.2f}]",
    transform=aF.transAxes,
    ha="right",
    va="bottom",
    fontsize=FS_LEG - 1,
    color="#6a3d9a",
)
aF.text(0.0, 1.03, "C", transform=aF.transAxes, fontsize=FS_LETTER, fontweight="bold", va="bottom")
aF.text(
    0.5,
    1.03,
    "B-factor versus exposure",
    transform=aF.transAxes,
    fontsize=FS_HEAD - 1.5,
    ha="center",
    va="bottom",
)

fig.savefig(OUT / "fig8_pdb_survey.pdf")
fig.savefig(OUT / "fig8_pdb_survey.png", dpi=600)
plt.close(fig)
print("wrote figure8_pdb_survey ; matched-exposure error bars = protein-clustered bootstrap SE (per bin)")
print("per-bin protein-clustered SE (Arg,Lys):", np.round(se_bin[ntot.min(1) >= 20], 3).tolist()[:3], "...")
