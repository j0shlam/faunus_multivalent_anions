#!/usr/bin/env python3
"""Figure 2: simulated and measured reduced second virial coefficients against ionic strength.

Top row: simulated WT b2* for anion valency -1 to -4, lines only (lysozyme pH 7, RNase A pH 5,
alpha-Cgn pH 5). Bottom row: measured reduced b22 with its reported errors, one marker per salt.
The two are reduced with different hard-sphere diameters (simulation: PMF contact separation;
experiment: hydrodynamic diameter), so they are not on a common scale and the y-axes are not shared.
Experimental salts are chemically specific and are not colour-matched to a simulated valency.
The spread of b2* with the PMF reference (b2_lo/b2_hi) is not a statistical error and is not drawn.

Reads   data/derived/b22_simulated.csv, data/experimental/b22_experimental.csv
        The measured b22 table is not distributed with this repository; supply it to rebuild Figure 2.
        Columns used: protein, salt, IS_mM (ionic strength, mM), b22_reduced, b22_err.
Writes  figures/main/fig2_b22.png
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import pandas as pd
from pathlib import Path
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import DERIVED, EXPERIMENTAL, FIG_MAIN

F2 = FIG_MAIN
exp = pd.read_csv(EXPERIMENTAL / "b22_experimental.csv")
sim = pd.read_csv(DERIVED / "b22_simulated.csv")
sim = sim[sim.variant == "WT"]
sim["I_mM"] = sim.I_counts_M * 1000
COND = [("lysozyme", 7, "lysozyme"), ("ribonuclease", 5, "RNase A"), ("acgn", 5, r"$\alpha$-Cgn")]
ZP = {"lysozyme": "+7.91", "ribonuclease": "+7.77", "acgn": "+7.12"}  # net charge reminder (as Figure 1)
ZC = {1: "#0072B2", 2: "#009E73", 3: "#E69F00", 4: "#CC79A7"}
SALT_M = {
    "NaCl": ("o", "#333333"),
    "NaCitrate": ("s", "#8c564b"),
    "citrate": ("s", "#8c564b"),
    "Na2SO4": ("^", "#17becf"),
    "Na-phosphate": ("D", "#7f4fbf"),
    "STPP": ("*", "#d62728"),
    "TPP": ("*", "#d62728"),
    "ATP": ("P", "#e377c2"),
    "NaPP": ("X", "#2ca02c"),
}
SALT_SIZE = {
    "NaPP": 6.0,
    "ATP": 6.0,
    "STPP": 7.5,
    "TPP": 7.5,
}  # star reads small -> TPP/STPP enlarged; ATP & pyrophosphate bigger


# single global x-range (ionic strength) shared across ALL three proteins and both rows
_allI = pd.concat([sim.I_mM, exp.IS_mM]).dropna()
GXLIM = (_allI.min() * 0.7, _allI.max() * 1.4)
# The published figure's upper x-limit was computed from the full workbook table, whose largest
# ionic strength (1005.21 mM) belongs to an RNase A series that is not shown in the figure. Pin the
# limit to the published value so this script reproduces the manuscript figure exactly.
GXLIM = (GXLIM[0], 1005.21 * 1.4)
XLIM = {prot: GXLIM for prot, ph, _ in COND}


def pad_range(lo, hi, f=0.06):
    m = (hi - lo) * f
    return lo - m, hi + m


# shared y-range within each row (sim top; experiment bottom) — separate scales (different sigma)
SIM_YL = (-50.0, 25.0)  # fixed, shared A-C; deepest well ~-45, no dead space below -50
_ew = exp.b22_reduced.dropna()
EXP_YL = pad_range(_ew.min(), _ew.max())


def sim_lines(ax, prot, ph):
    s = sim[(sim.protein == prot) & (sim.pH == ph)]
    for z in (1, 2, 3, 4):
        d = s[s.anion_valency == z].sort_values("I_mM")
        if len(d):
            ax.plot(d.I_mM, d.b2, color=ZC[z], lw=1.3, marker="o", ms=2.5, markeredgewidth=0)


def exp_points(ax, prot, ph):
    e = exp[
        exp.protein == prot
    ]  # the table holds exactly the points of this panel (lysozyme: pH 7 + the pH-9 polyphosphate series)
    for salt in e.salt.unique():
        d = e[e.salt == salt].sort_values("IS_mM")
        mk, c = SALT_M.get(salt, ("o", "0.4"))
        ax.errorbar(
            d.IS_mM,
            d.b22_reduced,
            yerr=d.b22_err,
            fmt=mk,
            color=c,
            ms=SALT_SIZE.get(salt, 4.0),
            mfc=c,
            elinewidth=0.6,
            capsize=1.5,
            lw=0,
            markeredgewidth=0.4,
            markeredgecolor="white",
        )
    return len(e)


zh = [
    mlines.Line2D([], [], color=ZC[z], lw=1.4, marker="o", ms=2.5, label=f"−{z}") for z in (1, 2, 3, 4)
]  # ms matches sim_lines
# merged salt legend (NaCitrate=citrate; TPP=STPP=tripolyphosphate); formulas w/ subscripts.
# NO per-salt anion charge shown: speciation is pH-dependent (differs pH5 vs pH7) and unverified,
# so a single assigned charge would be wrong for one panel -> salt NAMES only.
SALT_LEG = [
    ("o", "#333333", "NaCl", 4),
    ("^", "#17becf", r"$\mathrm{Na_2SO_4}$", 4),
    ("D", "#7f4fbf", "Phosphate", 4),
    ("s", "#8c564b", "Citrate", 4),
    ("X", "#2ca02c", "Pyrophosphate", 6),
    ("*", "#d62728", "TPP", 7.5),
    ("P", "#e377c2", "ATP", 6),
]
sh = [mlines.Line2D([], [], color=c, marker=m, ms=s, lw=0, label=lab) for m, c, lab, s in SALT_LEG]

# manuscript-matched sizes (two-column final width): axis labels & headings 10,
# ticks & legends 8.5, panel letters 11 bold, charge annotations 8.5.
FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD, FS_Z = (
    10,
    8.5,
    6.5,
    11,
    10,
    8.5,
)  # legend text small; rest at manuscript size


def tag(ax, letter, heading=None):
    ax.text(
        0.0,
        1.02,
        letter,
        transform=ax.transAxes,
        fontsize=FS_LETTER,
        fontweight="bold",
        va="bottom",
        ha="left",
    )
    if heading:
        ax.text(0.10, 1.03, heading, transform=ax.transAxes, fontsize=FS_HEAD, va="bottom", ha="left")


# ================= Version B: separate aligned panels (sim top, exp bottom) =================
figB, ax = plt.subplots(2, 3, figsize=(183 * MM, 104 * MM))
for j, (prot, ph, lab) in enumerate(COND):
    a = ax[0][j]
    a.axhline(0, color="0.7", lw=0.5, ls="--")
    remove_spines(a)
    sim_lines(a, prot, ph)
    a.set_xscale("log")
    a.set_xlim(*XLIM[prot])
    a.set_ylim(*SIM_YL)
    tag(a, "ABC"[j], f"{lab}, pH {ph}")
    a.tick_params(labelsize=FS_TICK, labelbottom=False)
    a.text(
        0.03,
        0.05,
        f"$Z\\approx{ZP[prot]}$",
        transform=a.transAxes,
        ha="left",
        va="bottom",
        fontsize=FS_Z,
        color="0.35",
    )
    if j == 0:
        a.set_ylabel(r"simulated $b_{22}^{*}$" + "\n(reduced, contact $\\sigma$)", fontsize=FS_AXIS)
    else:
        a.tick_params(labelleft=False)
    b = ax[1][j]
    b.axhline(0, color="0.7", lw=0.5, ls="--")
    remove_spines(b)
    b.set_xscale("log")
    b.set_xlim(*XLIM[prot])
    b.set_ylim(*EXP_YL)
    n = exp_points(b, prot, ph)
    if n == 0:
        raise SystemExit(f"no experimental b22 for {prot} pH {ph} in data/experimental/b22_experimental.csv")
    tag(b, "DEF"[j])
    b.tick_params(labelsize=FS_TICK)
    b.set_xlabel(r"ionic strength $I$ (mM)", fontsize=FS_AXIS)
    if j == 0:
        b.set_ylabel(r"experimental $b_{22}$" + "\n(reduced, Rh $\\sigma$)", fontsize=FS_AXIS)
    else:
        b.tick_params(labelleft=False)
ax[0][2].legend(
    handles=zh,
    fontsize=FS_LEG,
    frameon=False,
    loc="lower right",
    ncol=1,
    title="Anion Valency",
    title_fontsize=FS_LEG,
    handlelength=1.4,
    labelspacing=0.25,
    borderpad=0.3,
)
# salt legend in the empty upper-right of panel F (single column, frameless, same size as valency legend)
ax[1][2].legend(
    handles=sh,
    fontsize=FS_LEG,
    frameon=False,
    loc="upper right",
    ncol=1,
    title="Experimental salt",
    title_fontsize=FS_LEG,
    handlelength=1.0,
    labelspacing=0.12,
    handletextpad=0.3,
    borderpad=0.15,
    borderaxespad=0.2,
)
figB.tight_layout()
figB.subplots_adjust(hspace=0.18)
figB.savefig(F2 / "fig2_b22.png", dpi=1000)
plt.close(figB)
print("wrote Version B")
