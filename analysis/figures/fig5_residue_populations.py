#!/usr/bin/env python3
"""Figure 5: anion population at Arg and Lys residues, WT and label-swap models.

Left axis: mean anion population within delta = 1 A beyond contact per Arg and per Lys residue, for
the WT model and the all-Arg / all-Lys label swaps (same coordinates and charges, only the bead type
changes). Right axis: the whole-protein population in the same domain. Anion valency -1 and -4, all
seven salts, lysozyme pH 7, RNase A pH 5, alpha-Cgn pH 5. Plotting only.

Reads   data/derived/residue_populations_fig5.csv (from analysis/derive/residue_populations_fig5.py)
Writes  figures/main/fig5_residue_populations.{pdf,png}
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import sys
from pathlib import Path
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import DERIVED, FIG_MAIN

OUT = FIG_MAIN
AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
PROT = [
    ("lysozyme", 7, "Lysozyme, pH 7"),
    ("ribonuclease", 5, "RNase A, pH 5"),
    ("acgn", 5, r"$\alpha$-Cgn, pH 5"),
]
CSS = ["0.001", "0.002", "0.005", "0.01", "0.02", "0.04", "0.05"]
DELTA = 1.0
KNN = 24  # r_lig read per run from output.yaml
ARGC, LYSC = "#d62728", "#1f77b4"
ZP = {"lysozyme": 7.91, "ribonuclease": 7.77, "acgn": 7.12}
FS_AX, FS_TK, FS_LG, FS_LT, FS_HD = 8.6, 7.4, 7.0, 9.5, 8.8

# populations come from analysis/derive/residue_populations_fig5.py (needs the Zenodo density maps)
D = pd.read_csv(DERIVED / "residue_populations_fig5.csv")

fig, ax = plt.subplots(2, 3, figsize=(183 * MM, 108 * MM))
VS = {"WT": dict(ls=(0, (3, 1.6)), mfc="white"), "ARG": dict(ls="-", mfc=None), "LYS": dict(ls="-", mfc=None)}
for r_, z in enumerate((1, 4)):
    for j, (p, ph, lab) in enumerate(PROT):
        a = ax[r_][j]
        remove_spines(a)
        d = D[(D.protein == p) & (D.z == -z)]
        for var in ("WT", "ARG", "LYS"):
            t = d[d.variant == var].sort_values("I_mM")
            if not len(t):
                continue
            if var in ("WT", "ARG"):
                a.plot(
                    t.I_mM,
                    t.arg,
                    marker="o",
                    ms=3.6,
                    lw=1.3,
                    color=ARGC,
                    ls=VS[var]["ls"],
                    mfc=("white" if var == "WT" else ARGC),
                )
            if var in ("WT", "LYS"):
                a.plot(
                    t.I_mM,
                    t.lys,
                    marker="s",
                    ms=3.4,
                    lw=1.3,
                    color=LYSC,
                    ls=VS[var]["ls"],
                    mfc=("white" if var == "WT" else LYSC),
                )
        a2 = a.twinx()
        a2.spines["top"].set_visible(False)
        a2.spines["left"].set_visible(False)
        a2.spines["right"].set_visible(True)
        a2.spines["right"].set_color("0.55")
        a2.spines["right"].set_linewidth(0.8)
        for var, col in (("WT", "0.55"), ("ARG", "#f0a0a0"), ("LYS", "#a8c8e8")):
            t = d[d.variant == var].sort_values("I_mM")
            if len(t):
                a2.plot(t.I_mM, t.total, ls="-", lw=1.0, color=col)
        a2.set_ylim(bottom=0)
        a2.tick_params(axis="y", labelsize=FS_TK - 0.8, colors="0.55", length=3, width=0.8, direction="out")
        a.set_xscale("log")
        a.set_ylim(bottom=0)
        a.tick_params(labelsize=FS_TK, length=3, width=0.7, direction="out")
        if r_ == 0:
            a.set_title(lab, fontsize=FS_HD, pad=4)
        if r_ == 1:
            a.set_xlabel("ionic strength $I$ (mM)", fontsize=FS_AX)
        a.text(
            0.04,
            0.95,
            ("ABC" if r_ == 0 else "DEF")[j],
            transform=a.transAxes,
            fontsize=FS_LT,
            fontweight="bold",
            va="top",
        )
        a.text(0.04, 0.80, f"$z=-{z}$", transform=a.transAxes, fontsize=FS_LG)
        if r_ == 0:
            a.text(0.04, 0.66, f"$Z_p$ = +{ZP[p]:.1f}", transform=a.transAxes, fontsize=FS_LG, color="0.3")
        if j == 0:
            a.set_ylabel(r"$N_{\rm bound}$ per Arg or Lys" + "\n" + r"($\delta \leq 1$ Å)", fontsize=FS_AX)
        if j == 2:
            a2.set_ylabel(r"$N_{\rm bound}$, whole protein", fontsize=FS_AX - 0.4, color="0.55")
h = [
    mlines.Line2D(
        [], [], color=ARGC, marker="o", ms=3.8, lw=1.3, ls=(0, (3, 1.6)), mfc="white", label="WT: per Arg"
    ),
    mlines.Line2D(
        [], [], color=LYSC, marker="s", ms=3.6, lw=1.3, ls=(0, (3, 1.6)), mfc="white", label="WT: per Lys"
    ),
    mlines.Line2D([], [], color=ARGC, marker="o", ms=3.8, lw=1.3, label="all-Arg: per Arg"),
    mlines.Line2D([], [], color=LYSC, marker="s", ms=3.6, lw=1.3, label="all-Lys: per Lys"),
    mlines.Line2D([], [], color="0.55", lw=1.0, label="whole protein (right axis)"),
]
fig.legend(
    handles=h,
    frameon=False,
    fontsize=FS_LG,
    ncol=5,
    loc="lower center",
    bbox_to_anchor=(0.53, 0.022),
    handlelength=2.0,
    columnspacing=1.4,
)
fig.tight_layout(rect=[0, 0.065, 1, 1])
fig.subplots_adjust(hspace=0.26, wspace=0.46)
fig.savefig(OUT / "fig5_residue_populations.pdf")
fig.savefig(OUT / "fig5_residue_populations.png", dpi=600)
print("\nadditivity check — basic-residue cells as a fraction of all cells (10 mM, WT):")
for p, ph, _ in PROT:
    for z in (1, 4):
        t = D[(D.protein == p) & (D.variant == "WT") & (D.z == -z) & (D.Cs_mM == 10)]
        if len(t):
            r = t.iloc[0]
            basic = r.arg * r.n_ARG + r.lys * r.n_LYS
            print(f"  {p:13s} z=-{z}: basic {basic:.3f} of total {r.total:.3f}  ({100*basic/r.total:.0f}%)")
