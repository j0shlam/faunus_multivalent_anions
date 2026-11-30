#!/usr/bin/env python3
"""SI figures: every WT PMF, one figure per protein.

Rows pH 5, 7, 9; columns anion valency -1 to -4; colour = the seven added-salt concentrations.
Same reference as Figure 1 (mean over the outermost 15 % of separations set to zero).

Reads   data/processed/pmf/*/pmf.csv
Writes  figures/si/figS_pmf_{lysozyme,ribonuclease,acgn}.{pdf,png}
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import sys
import glob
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
from common import PROCESSED, FIG_SI

PMFB = PROCESSED / "pmf"
OUT = FIG_SI
PLAB = {"lysozyme": "Lysozyme", "ribonuclease": "RNase A", "acgn": r"$\alpha$-Cgn"}
XL = {"lysozyme": (25, 82), "ribonuclease": (25, 70), "acgn": (32, 80)}
YL = {"lysozyme": (-4.2, 7.2), "ribonuclease": (-3.0, 4.0), "acgn": (-4.5, 5.0)}
MAIN_PH = {"lysozyme": 7, "ribonuclease": 5, "acgn": 5}
CS = ["0.001", "0.002", "0.005", "0.01", "0.02", "0.04", "0.05"]
CS_MM = {"0.001": "1", "0.002": "2", "0.005": "5", "0.01": "10", "0.02": "20", "0.04": "40", "0.05": "50"}
CMAP = plt.cm.viridis(np.linspace(0.05, 0.92, len(CS)))
CCOL = {cs: CMAP[i] for i, cs in enumerate(CS)}
FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD = 10, 8.5, 8, 11, 10


def pmf(prot, ph, cs, z):
    f = glob.glob(str(PMFB / f"{prot}_WT_ph{ph}" / f"pmf-{prot}_WT_ph{ph}-Cs{cs}-anion{z}" / "pmf.csv"))
    if not f:
        return None
    p = pd.read_csv(f[0]).sort_values("cv")
    ref = p.pmf_kT[p.cv >= p.cv.quantile(0.85)].mean()
    return p.cv.values, (p.pmf_kT - ref).values


for prot in ["lysozyme", "ribonuclease", "acgn"]:
    fig, ax = plt.subplots(3, 4, figsize=(183 * MM, 150 * MM), sharex=True, sharey=True)
    for ri, ph in enumerate([5, 7, 9]):
        for ci, z in enumerate([1, 2, 3, 4]):
            a = ax[ri][ci]
            remove_spines(a)
            a.axhline(0, color="0.65", lw=0.6, zorder=0)
            for cs in CS:
                d = pmf(prot, ph, cs, z)
                if d is None:
                    continue
                x, w = d
                m = (x >= XL[prot][0] - 1) & (x <= XL[prot][1])
                a.plot(x[m], w[m], color=CCOL[cs], lw=1.1, solid_capstyle="round")
            a.set_xlim(*XL[prot])
            a.set_ylim(*YL[prot])
            a.tick_params(labelsize=FS_TICK)
            a.text(
                0.04,
                0.95,
                "ABCDEFGHIJKL"[ri * 4 + ci],
                transform=a.transAxes,
                fontsize=FS_LETTER,
                fontweight="bold",
                va="top",
            )
            if MAIN_PH[prot] == ph and ci == 3:
                a.text(
                    0.96,
                    0.95,
                    "main-text pH",
                    transform=a.transAxes,
                    ha="right",
                    va="top",
                    fontsize=FS_LEG - 1.5,
                    color="#cc5500",
                    style="italic",
                )
            if ri == 0:
                a.text(
                    0.5,
                    1.04,
                    f"anion −{z}",
                    transform=a.transAxes,
                    fontsize=FS_HEAD,
                    ha="center",
                    va="bottom",
                )
            if ri == 2:
                a.set_xlabel(r"$R$ (Å)", fontsize=FS_AXIS)
            if ci == 0:
                a.set_ylabel(f"pH {ph}\n" + r"$w(R)/k_BT$", fontsize=FS_AXIS)
            else:
                a.tick_params(labelleft=False)
    ch = [mlines.Line2D([], [], color=CCOL[cs], lw=1.8, label=CS_MM[cs] + " mM") for cs in CS]
    fig.legend(
        handles=ch,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.0),
        ncol=7,
        frameon=False,
        fontsize=FS_LEG,
        title="nominal added-salt concentration",
        title_fontsize=FS_LEG,
        columnspacing=1.2,
        handlelength=1.6,
    )
    fig.suptitle(PLAB[prot], fontsize=FS_HEAD + 1, y=0.995)
    fig.tight_layout(rect=[0, 0.045, 1, 0.985])
    fig.subplots_adjust(hspace=0.12, wspace=0.10)
    stem = f"figS_pmf_{prot}"
    fig.savefig(OUT / f"{stem}.pdf")
    fig.savefig(OUT / f"{stem}.png", dpi=600)
    plt.close(fig)
    print("wrote", stem)
print("done.")
