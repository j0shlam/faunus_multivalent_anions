#!/usr/bin/env python3
"""Figure 1: WT protein-protein potentials of mean force.

Lysozyme pH 7, RNase A pH 5 and alpha-Cgn pH 5; anion valency -1 to -4 (colour) at 1, 10 and 40 mM
added salt (line style). Each PMF is shifted so the mean over its outermost 15 % of separations is
zero; no smoothing.

Reads   data/processed/pmf/*/pmf.csv
Writes  figures/main/fig1_pmfs.{pdf,png}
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
from common import PROCESSED, FIG_MAIN

BASE = PROCESSED / "pmf"
OUT = FIG_MAIN
# protein, pH, label, net charge Z, x-limits
COND = [
    ("lysozyme", 7, "Lysozyme", "+7.91", (25, 82)),
    ("ribonuclease", 5, "RNase A", "+7.77", (25, 70)),
    ("acgn", 5, r"$\alpha$-Cgn", "+7.12", (32, 80)),
]
ZC = {1: "#0072B2", 2: "#009E73", 3: "#E69F00", 4: "#CC79A7"}
CST3 = {"0.001": ("-", "1 mM"), "0.01": ((0, (4, 2)), "10 mM"), "0.04": ((0, (1, 1.3)), "40 mM")}
YL = (-4.0, 7.0)
YTICKS = [-4, -2, 0, 2, 4, 6]
LW = 1.25
FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD = 10, 8.5, 8, 11, 10


def pmf(prot, ph, cs, z):
    f = BASE / f"{prot}_WT_ph{ph}" / f"pmf-{prot}_WT_ph{ph}-Cs{cs}-anion{z}" / "pmf.csv"
    if not f.is_file():
        return None
    p = pd.read_csv(f).sort_values("cv")
    ref = p.pmf_kT[p.cv >= p.cv.quantile(0.85)].mean()  # far-field reference: full sampled range
    return p.cv.values, (p.pmf_kT - ref).values


def build(h_mm, stem):
    fig, ax = plt.subplots(1, 3, figsize=(183 * MM, h_mm * MM), sharey=True)
    for i, (prot, ph, plab, Z, xl) in enumerate(COND):
        a = ax[i]
        remove_spines(a)
        a.axhline(0, color="0.65", lw=0.6, zorder=0)
        for cs, (ls, _) in CST3.items():
            for z in (1, 2, 3, 4):
                d = pmf(prot, ph, cs, z)
                if d is None:
                    continue
                x, w = d
                m = (x >= xl[0] - 1) & (x <= xl[1])
                a.plot(x[m], w[m], color=ZC[z], ls=ls, lw=LW, solid_capstyle="round")
        a.set_xlim(*xl)
        a.set_ylim(*YL)
        a.set_yticks(YTICKS)
        a.tick_params(labelsize=FS_TICK)
        a.text(0.0, 1.02, "ABC"[i], transform=a.transAxes, fontsize=FS_LETTER, fontweight="bold", va="bottom")
        a.text(0.15, 1.03, f"{plab}, pH {ph}", transform=a.transAxes, fontsize=FS_HEAD, va="bottom")
        a.set_xlabel(r"$R$ (Å)", fontsize=FS_AXIS)
        a.text(
            0.96,
            0.05,
            f"$Z\\approx{Z}$",
            transform=a.transAxes,
            ha="right",
            va="bottom",
            fontsize=FS_TICK,
            color="0.35",
        )
        if i == 0:
            a.set_ylabel(r"$w(R)/k_BT$", fontsize=FS_AXIS)
        else:
            a.tick_params(labelleft=False)
    # legends in the empty top-right of panel C: valency on one row, concentration on the next
    vh = [mlines.Line2D([], [], color=ZC[z], lw=1.8, label=f"−{z}") for z in (1, 2, 3, 4)]
    cs_keys = list(CST3)  # [1 mM, 10 mM, 40 mM]
    _blank = mlines.Line2D([], [], ls="", label=" ")  # column-major fill: 1mM/blank | 10mM/40mM
    ch = [
        mlines.Line2D([], [], color="0.35", lw=1.5, ls=CST3[cs_keys[0]][0], label=CST3[cs_keys[0]][1]),
        _blank,
        mlines.Line2D([], [], color="0.35", lw=1.5, ls=CST3[cs_keys[1]][0], label=CST3[cs_keys[1]][1]),
        mlines.Line2D([], [], color="0.35", lw=1.5, ls=CST3[cs_keys[2]][0], label=CST3[cs_keys[2]][1]),
    ]
    aC = ax[2]
    lgv = aC.legend(
        handles=vh,
        loc="upper right",
        bbox_to_anchor=(1.0, 1.0),
        ncol=4,
        frameon=False,
        fontsize=FS_LEG - 0.5,
        title="anion valency",
        title_fontsize=FS_LEG - 0.5,
        columnspacing=0.8,
        handlelength=1.2,
        handletextpad=0.4,
        borderpad=0.15,
    )
    aC.add_artist(lgv)
    aC.legend(
        handles=ch,
        loc="upper right",
        bbox_to_anchor=(1.0, 0.82),
        ncol=2,
        frameon=False,
        fontsize=FS_LEG - 0.5,
        title="concentration",
        title_fontsize=FS_LEG - 0.5,
        columnspacing=0.8,
        handlelength=1.8,
        handletextpad=0.4,
        borderpad=0.15,
    )
    fig.tight_layout()
    fig.subplots_adjust(wspace=0.08)
    fig.savefig(OUT / f"{stem}.pdf")
    fig.savefig(OUT / f"{stem}.png", dpi=1000)
    plt.close(fig)
    print("wrote", stem, f"({h_mm} mm)")


build(75, "fig1_pmfs")
