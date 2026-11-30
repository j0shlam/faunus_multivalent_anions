#!/usr/bin/env python3
"""SI figures: Figure 7 at pH 5, 7 and 9.

Anion population N_1 at each Arg and Lys against (1) the local potential phi and (2) the side-chain
charge-site area, for the three WT proteins at each pH; monovalent anions at 50 mM and tetravalent
at 5 mM. Definitions as in Figure 7; phi uses the charges of each pH's model.

Reads   data/derived/residue_descriptors.csv
Writes  figures/si/figS_potential_binding_pH.{pdf,png}, figures/si/figS_area_binding_pH.{pdf,png}
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4

from common import DERIVED, FIG_SI

OUT = FIG_SI
AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
PROTS = [("lysozyme", "Lysozyme"), ("ribonuclease", "RNase A"), (r"acgn", r"$\alpha$-Cgn")]
PHS = [5, 7, 9]
COND = [(-1, "0.05"), (-4, "0.005")]  # matched nominal I = 50 mM
MAIN_PH = {"lysozyme": 7, "ribonuclease": 5, "acgn": 5}
LB = 7.0057
I_M = 0.05
KAPPA = np.sqrt(8 * np.pi * LB * I_M * 6.02214076e-4)
DELTAS = (1.0, 2.0, 5.0)
KNN = 24
SURF_MAX = 8.0
RPROBE = 2.0
NPT = 960
ARGC, LYSC = "#d62728", "#1f77b4"
FS_AX, FS_TK, FS_LG, FS_HD = 8.8, 7.6, 7.4, 9.0


T = pd.read_csv(DERIVED / "residue_descriptors.csv")  # from analysis/derive/residue_descriptors.py


# ------------------------------- figures -------------------------------
def panels(xcol, xlab, fname, fits):
    fig, ax = plt.subplots(3, 3, figsize=(183 * MM, 168 * MM))
    for i, ph in enumerate(PHS):
        for j, (p, plab) in enumerate(PROTS):
            a = ax[i][j]
            remove_spines(a)
            a.spines["right"].set_visible(True)
            a.spines["right"].set_color("0.6")
            a2 = a.twinx()
            a2.spines["top"].set_visible(False)
            a2.spines["right"].set_color("0.6")
            t1 = T[(T.protein == p) & (T.pH == ph) & (T.z == -1)]
            t4 = T[(T.protein == p) & (T.pH == ph) & (T.z == -4)]
            for aa, c in (("R", ARGC), ("K", LYSC)):
                a2.plot(
                    t1[t1.aa == aa][xcol],
                    t1[t1.aa == aa].N_1,
                    "o",
                    ms=4.0,
                    lw=0,
                    mfc="none",
                    mec=c,
                    mew=1.0,
                    alpha=0.9,
                    zorder=2,
                )
                a.plot(
                    t4[t4.aa == aa][xcol],
                    t4[t4.aa == aa].N_1,
                    "o",
                    ms=4.4,
                    lw=0,
                    mfc=c,
                    mec="white",
                    mew=0.5,
                    alpha=0.95,
                    zorder=4,
                )
            if fits:
                for tt, axx, st, cc in ((t1, a2, (0, (3, 1.6)), "0.55"), (t4, a, "-", "0.2")):
                    co = np.polyfit(tt[xcol], tt.N_1, 1)
                    xs = np.linspace(tt[xcol].min(), tt[xcol].max(), 40)
                    axx.plot(xs, np.polyval(co, xs), ls=st, color=cc, lw=1.1, zorder=1)
                a.text(
                    0.05,
                    0.97,
                    f"$\\rho$={spearmanr(t4[xcol], t4.N_1).statistic:+.2f}",
                    transform=a.transAxes,
                    fontsize=FS_LG,
                    va="top",
                    color="0.15",
                )
                a.text(
                    0.05,
                    0.84,
                    f"$\\rho$={spearmanr(t1[xcol], t1.N_1).statistic:+.2f}",
                    transform=a.transAxes,
                    fontsize=FS_LG,
                    va="top",
                    color="0.55",
                )
            # shared scales across pH within a protein
            c4 = T[(T.protein == p) & (T.z == -4)].N_1.max() * 1.14
            c1 = T[(T.protein == p) & (T.z == -1)].N_1.max() * 1.14
            a.set_ylim(0, c4)
            a2.set_ylim(0, c1)
            xlo, xhi = T[T.protein == p][xcol].min(), T[T.protein == p][xcol].max()
            pad = 0.10 * (xhi - xlo)
            a.set_xlim(xlo - pad, xhi + pad)
            a2.set_xlim(xlo - pad, xhi + pad)
            a.set_zorder(a2.get_zorder() + 1)
            a.patch.set_visible(False)
            a.set_title(
                r"$\bf{" + "ABCDEFGHI"[3 * i + j] + r"}$" + ("  " + plab if i == 0 else ""),
                fontsize=FS_HD,
                pad=3,
                loc="left",
            )
            a.tick_params(labelsize=FS_TK, length=3, width=0.7)
            a2.tick_params(labelsize=FS_TK, length=3, width=0.7, colors="0.5")
            if i == 2:
                a.set_xlabel(xlab, fontsize=FS_AX - 0.6)
            if j == 0:
                a.set_ylabel(f"pH {ph}\n" + r"$N_{\rm bound}$,  $z=-4$", fontsize=FS_AX)
            if j == 2:
                a2.set_ylabel(r"$N_{\rm bound}$,  $z=-1$", fontsize=FS_AX, color="0.5", labelpad=2)
    h = [
        mlines.Line2D([], [], lw=0, marker="o", ms=4.2, mfc=ARGC, mec="white", mew=0.4, label="Arg"),
        mlines.Line2D([], [], lw=0, marker="o", ms=4.2, mfc=LYSC, mec="white", mew=0.4, label="Lys"),
        mlines.Line2D(
            [],
            [],
            lw=0,
            marker="o",
            ms=4.2,
            mfc="0.35",
            mec="white",
            mew=0.4,
            label="tetravalent, $C_s$ = 5 mM (left axis)",
        ),
        mlines.Line2D(
            [],
            [],
            lw=0,
            marker="o",
            ms=4.0,
            mfc="none",
            mec="0.4",
            mew=1.0,
            label="monovalent, $C_s$ = 50 mM (right axis)",
        ),
    ]
    fig.legend(
        handles=h,
        frameon=False,
        fontsize=FS_LG,
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.012),
        handletextpad=0.3,
        columnspacing=1.2,
    )
    fig.tight_layout(rect=[0.005, 0.055, 0.995, 1.0])
    fig.subplots_adjust(wspace=0.52, hspace=0.42)
    fig.savefig(OUT / f"{fname}.pdf")
    fig.savefig(OUT / f"{fname}.png", dpi=600)
    plt.close(fig)
    print("wrote", fname)


panels("phi", r"local potential $\phi$ ($k_BT/e$)", "figS_potential_binding_pH", fits=True)
panels("area_sidechain_site", r"charge-site accessible area (Å$^2$)", "figS_area_binding_pH", fits=False)
