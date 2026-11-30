#!/usr/bin/env python3
"""Figure 7: anion population at each Arg and Lys against local potential and charge-site area.

Panels A-C: population N_1 (within 1 A beyond contact) against the Debye-Hueckel potential phi at the
residue's side-chain charge site from every other protein charge (a terminal charge on the same
residue is included)
(kappa^2 = 8 pi l_B I, 1/kappa = 13.73 A at I = 50 mM). Panels D-F: N_1 against the accessible area of
that side-chain charge site. Monovalent anions at 50 mM and tetravalent anions at 5 mM, which give the
same nominal ionic strength (50 mM). Lysozyme pH 7, RNase A pH 5, alpha-Cgn pH 5; Spearman rho
annotated.

Reads   data/derived/residue_descriptors.csv
Writes  figures/main/fig7_potential_binding.{pdf,png},
        data/derived/fig7_potential_binding_{source,stats}.csv (plotted points and correlations)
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
from common import DERIVED, FIG_MAIN

SRC = DERIVED / "residue_descriptors.csv"
OUT = FIG_MAIN
PH = {"lysozyme": 7, "ribonuclease": 5, "acgn": 5}
PROT = [("lysozyme", "Lysozyme, pH 7"), ("ribonuclease", "RNase A, pH 5"), ("acgn", r"$\alpha$-Cgn, pH 5")]
ARGC, LYSC = "#d62728", "#1f77b4"
FS_AX, FS_TK, FS_LG, FS_HD = 8.8, 7.6, 7.4, 9.0

D = pd.read_csv(SRC)
Mp = D[[PH[p] == ph for p, ph in zip(D.protein, D.pH)]].copy()
Mp = Mp[((Mp.z == -1) & np.isclose(Mp.Cs_mM, 50)) | ((Mp.z == -4) & np.isclose(Mp.Cs_mM, 5))]
Mp["aa"] = Mp.label.str[0]
Mp = Mp.rename(columns={"area_sidechain_site": "charge_site_accessible_area_A2"})
Mp[
    ["protein", "pH", "z", "Cs_mM", "label", "aa", "phi", "N_1", "charge_site_accessible_area_A2"]
].sort_values(["protein", "z", "label"]).to_csv(DERIVED / "fig7_potential_binding_source.csv", index=False)

ROWS = [
    ("phi", r"local potential $\phi$ ($k_BT/e$)"),
    ("charge_site_accessible_area_A2", r"charge-site accessible area (Å$^2$)"),
]
fig, ax = plt.subplots(2, 3, figsize=(183 * MM, 104 * MM))
stats = []
for r, (xv, xlab) in enumerate(ROWS):
    for j_, (p, lab) in enumerate(PROT):
        a = ax[r][j_]
        remove_spines(a)
        a.spines["right"].set_visible(True)
        a.spines["right"].set_color("0.6")
        a2 = a.twinx()
        a2.spines["top"].set_visible(False)
        a2.spines["right"].set_color("0.6")
        t1 = Mp[(Mp.protein == p) & (Mp.z == -1)]
        t4 = Mp[(Mp.protein == p) & (Mp.z == -4)]
        for aa, c in (("R", ARGC), ("K", LYSC)):
            s1 = t1[t1.aa == aa]
            a2.plot(s1[xv], s1.N_1, "o", ms=4.0, lw=0, mfc="none", mec=c, mew=1.0, alpha=0.9, zorder=2)
        if xv == "phi":
            co = np.polyfit(t1[xv], t1.N_1, 1)
            xs = np.linspace(t1[xv].min(), t1[xv].max(), 40)
            a2.plot(xs, np.polyval(co, xs), ls=(0, (3, 1.6)), color="0.55", lw=1.0, zorder=1)
        for aa, c in (("R", ARGC), ("K", LYSC)):
            s4 = t4[t4.aa == aa]
            a.plot(s4[xv], s4.N_1, "o", ms=4.4, lw=0, mfc=c, mec="white", mew=0.5, alpha=0.95, zorder=4)
        if xv == "phi":
            co = np.polyfit(t4[xv], t4.N_1, 1)
            xs = np.linspace(t4[xv].min(), t4[xv].max(), 40)
            a.plot(xs, np.polyval(co, xs), "-", color="0.2", lw=1.1, zorder=3)
        a.set_ylim(0, t4.N_1.max() * 1.14)
        a2.set_ylim(0, t1.N_1.max() * 1.14)
        xlo, xhi = Mp[Mp.protein == p][xv].min(), Mp[Mp.protein == p][xv].max()
        pad = 0.12 * (xhi - xlo)
        a.set_xlim(xlo - pad, xhi + pad)
        a2.set_xlim(xlo - pad, xhi + pad)
        a.set_zorder(a2.get_zorder() + 1)
        a.patch.set_visible(False)
        r4 = spearmanr(t4[xv], t4.N_1).statistic
        r1 = spearmanr(t1[xv], t1.N_1).statistic
        stats.append(dict(protein=p, x=xv, rho_tetravalent=r4, rho_monovalent=r1))
        if xv == "phi":
            a.text(
                0.05,
                0.97,
                f"$\\rho$={r4:+.2f}",
                transform=a.transAxes,
                fontsize=FS_LG,
                va="top",
                color="0.15",
            )
            a.text(
                0.05,
                0.84,
                f"$\\rho$={r1:+.2f}",
                transform=a.transAxes,
                fontsize=FS_LG,
                va="top",
                color="0.55",
            )
        a.set_title(
            r"$\bf{" + "ABCDEF"[r * 3 + j_] + r"}$" + ("  " + lab if r == 0 else ""),
            fontsize=FS_HD,
            pad=3,
            loc="left",
        )
        a.tick_params(labelsize=FS_TK, length=3, width=0.7)
        a2.tick_params(labelsize=FS_TK, length=3, width=0.7, colors="0.5")
        a.set_xlabel(xlab, fontsize=FS_AX - 0.6)
        if j_ == 0:
            a.set_ylabel(r"$N_{\rm bound}$,  $z=-4$", fontsize=FS_AX)
        if j_ == 2:
            a2.set_ylabel(r"$N_{\rm bound}$,  $z=-1$", fontsize=FS_AX, color="0.5", labelpad=2)
h = [
    mlines.Line2D([], [], lw=0, marker="o", ms=4.2, mfc=ARGC, mec="white", mew=0.4, label="Arg"),
    mlines.Line2D([], [], lw=0, marker="o", ms=4.2, mfc=LYSC, mec="white", mew=0.4, label="Lys"),
    mlines.Line2D(
        [], [], lw=0, marker="o", ms=4.2, mfc="0.35", mec="white", mew=0.4, label="tetravalent (left axis)"
    ),
    mlines.Line2D(
        [], [], lw=0, marker="o", ms=4.0, mfc="none", mec="0.4", mew=1.0, label="monovalent (right axis)"
    ),
]
fig.legend(
    handles=h,
    frameon=False,
    fontsize=FS_LG,
    ncol=4,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.028),
    handletextpad=0.3,
    columnspacing=1.2,
)
fig.tight_layout(rect=[0.005, 0.085, 0.995, 1.0])
fig.subplots_adjust(wspace=0.55, hspace=0.62)
fig.savefig(OUT / "fig7_potential_binding.pdf")
fig.savefig(OUT / "fig7_potential_binding.png", dpi=600)
S = pd.DataFrame(stats)
S.to_csv(DERIVED / "fig7_potential_binding_stats.csv", index=False)
pd.set_option("display.width", 200)
print(S.round(2).to_string(index=False))
print("\nwrote figures/main/fig7_potential_binding.{pdf,png}")
