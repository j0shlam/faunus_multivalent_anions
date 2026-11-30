#!/usr/bin/env python3
"""SI figure: WT reduced b2* against added salt at pH 5, 7 and 9 for the three proteins.

Reads   data/derived/b22_simulated.csv
Writes  figures/si/figS_b22_vs_pH.{pdf,png}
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
import matplotlib.ticker as mt
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import DERIVED, PROCESSED, FIG_SI

OUT = FIG_SI
PMFB = PROCESSED / "pmf"
ZC = {1: "#0072B2", 2: "#009E73", 3: "#E69F00", 4: "#CC79A7"}
PROTS = [("lysozyme", "Lysozyme"), ("ribonuclease", "RNase A"), ("acgn", r"$\alpha$-Cgn")]
MAIN = {("lysozyme", 7), ("ribonuclease", 5), ("acgn", 5)}
FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD = 10, 8.5, 8, 11, 10
a = pd.read_csv(DERIVED / "b22_simulated.csv")
WT = a[a.variant == "WT"]


def main_tag(ax, prot, ph):
    if (prot, ph) in MAIN:
        ax.text(
            0.96,
            0.95,
            "main text",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=FS_LEG - 1.5,
            color="#cc5500",
            style="italic",
        )


# ================= FIG 1: WT b22 vs Cs (per-column shared y; scales differ across proteins) =================
fig, ax = plt.subplots(3, 3, figsize=(183 * MM, 168 * MM), sharex=True)
YLIM = {
    p: (WT[WT.protein == p].b2.min() * 1.08, max(WT[WT.protein == p].b2.max() * 1.08, 1.5)) for p, _ in PROTS
}
for ri, ph in enumerate([5, 7, 9]):
    for ci, (prot, plab) in enumerate(PROTS):
        aa = ax[ri][ci]
        remove_spines(aa)
        aa.axhline(0, color="0.55", lw=0.7, ls="--", zorder=0)
        aa.set_xscale("log")
        d = WT[(WT.protein == prot) & (WT.pH == ph)]
        for z in [1, 2, 3, 4]:
            s = d[d.anion_valency == z].sort_values("Cs_nominal_M")
            aa.fill_between(s.Cs_nominal_M * 1000, s.b2_lo, s.b2_hi, color=ZC[z], alpha=0.12, lw=0)
            aa.plot(s.Cs_nominal_M * 1000, s.b2, color=ZC[z], lw=1.2, marker="o", ms=3.0, markeredgewidth=0)
        aa.set_ylim(*YLIM[prot])
        aa.tick_params(labelsize=FS_TICK)
        aa.xaxis.set_major_formatter(mt.LogFormatterSciNotation())
        aa.xaxis.set_minor_formatter(mt.NullFormatter())
        aa.text(
            0.035,
            0.95,
            "ABCDEFGHI"[ri * 3 + ci],
            transform=aa.transAxes,
            fontsize=FS_LETTER,
            fontweight="bold",
            va="top",
        )
        main_tag(aa, prot, ph)
        if ri == 0:
            aa.set_title(plab, fontsize=FS_HEAD, pad=3)
        if ri == 2:
            aa.set_xlabel(r"$C_s$ (mM)", fontsize=FS_AXIS)
        if ci == 0:
            aa.set_ylabel(f"pH {ph}\n" + r"WT $b_{22}^{*}$", fontsize=FS_AXIS)
zh = [mlines.Line2D([], [], color=ZC[z], lw=1.8, marker="o", ms=3.2, label=f"−{z}") for z in [1, 2, 3, 4]]
fig.legend(
    handles=zh,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.0),
    ncol=4,
    frameon=False,
    fontsize=FS_LEG,
    title="anion valency (band = far-field-reference sensitivity, Q∈{0.80,0.85,0.90})",
    title_fontsize=FS_LEG,
    columnspacing=1.2,
    handlelength=1.4,
)
fig.tight_layout(rect=[0, 0.04, 1, 1])
fig.subplots_adjust(hspace=0.14, wspace=0.24)
fig.savefig(OUT / "figS_b22_vs_pH.pdf")
fig.savefig(OUT / "figS_b22_vs_pH.png", dpi=600)
plt.close(fig)
print("wrote wt_b22_vs_pH  (per-column y:", {p: tuple(round(x, 1) for x in YLIM[p]) for p, _ in PROTS}, ")")
