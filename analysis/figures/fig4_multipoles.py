#!/usr/bin/env python3
"""Figure 4: mean protein-protein multipole interaction energies against separation.

Rows: monopole-dipole U_qmu, dipole-dipole U_mumu, monopole-quadrupole U_qTheta (k_BT). Columns:
lysozyme pH 7, RNase A pH 5, alpha-Cgn pH 5. Colour = anion valency, line style = 1/10/40 mM.
Mean energies over the sampled configurations (window-pooled), not free-energy contributions.

Reads   data/derived/multipoles.csv
Writes  figures/main/fig4_multipoles.{pdf,png}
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
import matplotlib.lines as mlines
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import DERIVED, FIG_MAIN, MAIN_PH

F5 = FIG_MAIN
S = pd.read_csv(DERIVED / "multipoles.csv")
S = S[
    [MAIN_PH[p] == ph for p, ph in zip(S.protein, S.pH)] & S.Cs_nominal_M.isin([0.001, 0.01, 0.04]).values
].reset_index(drop=True)  # the 1/10/40 mM conditions at the main-text pH
S["z"] = -S.anion_valency
PROT = [("lysozyme", "Lysozyme, pH 7"), ("ribonuclease", "RNase A, pH 5"), ("acgn", r"$\alpha$-Cgn, pH 5")]
TERMS = [
    ("Uqmu_kT", "monopole–dipole", r"$U_{q\mu}$"),
    ("Umumu_kT", "dipole–dipole", r"$U_{\mu\mu}$"),
    ("UqTheta_kT", "monopole–quadrupole", r"$U_{q\Theta}$"),
]
ZS = [1, 2, 3, 4]
ZCOL = {1: "#0072B2", 2: "#009E73", 3: "#E69F00", 4: "#CC79A7"}
CST = {0.001: ("-", "1 mM"), 0.01: ((0, (4, 2)), "10 mM"), 0.04: ((0, (1, 1.3)), "40 mM")}
CSV = [0.001, 0.01, 0.04]
LW = 1.2
LETT = [["A", "B", "C"], ["D", "E", "F"], ["G", "H", "I"]]

ROWLIM = {}
for col, _, _ in TERMS:
    v = S[col].values
    lo, hi = float(np.nanmin(v)), float(np.nanmax(v))
    pad = 0.08 * (hi - lo)
    ROWLIM[col] = (lo - pad, hi + pad)
# fixed x-limits, consistent with Figure 1 (lyso->82, RNase->70, acgn->80)
XLIM = {"lysozyme": (26, 82), "ribonuclease": (26, 70), "acgn": (33, 80)}
SHOW_TRUNC_RUG = False


def build(h_mm, stem):
    FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD = 9.5, 8.5, 8, 11, 9.5
    fig, ax = plt.subplots(3, 3, figsize=(183 * MM, h_mm * MM))
    for ri, (col, tname, tsym) in enumerate(TERMS):
        for ci, (p, plab) in enumerate(PROT):
            a = ax[ri][ci]
            remove_spines(a)
            a.axhline(0, color="0.6", lw=0.5)
            d = S[S.protein == p]
            for cs in CSV:
                for z in ZS:
                    g = d[(d.Cs_nominal_M == cs) & (d.z == z)].sort_values("R")
                    if g.empty:
                        continue
                    m = (g.R >= XLIM[p][0]) & (g.R <= XLIM[p][1])
                    a.plot(g.R[m], g[col][m], color=ZCOL[z], ls=CST[cs][0], lw=LW, solid_capstyle="round")
            lo, hi = ROWLIM[col]
            # truncation-error rug removed: the expansion is formally divergent over most of the
            # plotted range (R1+R2 ~ 51-54 A), so |tot-exact| mixes non-convergence with geometry
            # and is not interpretable. Each plotted term vanishes under isotropic sampling, so the
            # terms stand alone as orientational order parameters. Rug kept in .bak_withrug.
            if SHOW_TRUNC_RUG:
                pr = np.unique(d[d.trunc_abs_kT > 0.5].R.values)
                pr = pr[(pr >= XLIM[p][0]) & (pr <= XLIM[p][1])]
                if len(pr):
                    a.plot(
                        pr,
                        np.full(len(pr), lo + 0.03 * (hi - lo)),
                        "|",
                        color="0.55",
                        ms=3,
                        markeredgewidth=0.8,
                    )
            a.set_ylim(lo, hi)
            a.set_xlim(*XLIM[p])
            a.tick_params(labelsize=FS_TICK)
            # all panel letters at the top-RIGHT (consistent; clears the steep short-range curves
            # that rise at the left edge, especially the alpha-Cgn column)
            a.text(
                0.92,
                0.95,
                LETT[ri][ci],
                transform=a.transAxes,
                fontsize=FS_LETTER,
                fontweight="bold",
                va="top",
            )
            if ri == 0:
                a.set_title(plab, fontsize=FS_HEAD, pad=3)
            if ri == 2:
                a.set_xlabel(r"$R$ (Å)", fontsize=FS_AXIS)
            else:
                a.tick_params(labelbottom=False)
            if ci == 0:
                a.set_ylabel(f"{tname}\n{tsym}" + r" ($k_BT$)", fontsize=FS_AXIS)
            else:
                a.tick_params(labelleft=False)
    # legends in the empty lower-right of panel I (alpha-Cgn U_qTheta): valency row + concentration row
    vh = [mlines.Line2D([], [], color=ZCOL[z], lw=2, label=f"−{z}") for z in ZS]
    ch = [mlines.Line2D([], [], color="0.35", lw=1.5, ls=CST[cs][0], label=CST[cs][1]) for cs in CSV]
    aI = ax[2][2]
    _blank = mlines.Line2D([], [], ls="", label=" ")  # column-major fill: 1mM/blank | 10mM/40mM
    ch = [
        mlines.Line2D([], [], color="0.35", lw=1.5, ls=CST[CSV[0]][0], label=CST[CSV[0]][1]),
        _blank,
        mlines.Line2D([], [], color="0.35", lw=1.5, ls=CST[CSV[1]][0], label=CST[CSV[1]][1]),
        mlines.Line2D([], [], color="0.35", lw=1.5, ls=CST[CSV[2]][0], label=CST[CSV[2]][1]),
    ]
    lgc = aI.legend(
        handles=ch,
        loc="upper right",
        bbox_to_anchor=(1.0, 0.65),
        ncol=2,
        frameon=False,
        fontsize=FS_LEG,
        title="concentration",
        title_fontsize=FS_LEG,
        columnspacing=0.7,
        handlelength=1.8,
        handletextpad=0.4,
        labelspacing=0.2,
        borderpad=0.15,
    )
    aI.add_artist(lgc)
    aI.legend(
        handles=vh,
        loc="upper right",
        bbox_to_anchor=(1.0, 0.35),
        ncol=4,
        frameon=False,
        fontsize=FS_LEG,
        title="anion valency",
        title_fontsize=FS_LEG,
        columnspacing=0.7,
        handlelength=1.1,
        handletextpad=0.4,
        labelspacing=0.2,
        borderpad=0.15,
    )
    fig.tight_layout()
    fig.subplots_adjust(hspace=0.12, wspace=0.10)
    fig.savefig(F5 / f"{stem}.pdf")
    fig.savefig(F5 / f"{stem}.png", dpi=600)
    plt.close(fig)
    print("wrote", stem, f"({h_mm} mm)")


build(130, "fig4_multipoles")
