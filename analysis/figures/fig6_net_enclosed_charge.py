#!/usr/bin/env python3
"""Figure 6 and SI figure: net enclosed charge Z_enc against nominal ionic strength.

Main   WT lysozyme pH 7, RNase A pH 5, alpha-Cgn pH 5; anion valency -1 to -4; counting domains
       delta = 5 and 30 A.
SI     the same at pH 5, 7 and 9 with delta = 5, 12 and 30 A.
Z_enc = Z_p + <N_+> - |z| <N_->, from raw ion counts. Conditions flagged MARGINAL (Debye length not
well inside the box) are drawn with open, paler symbols.

Reads   data/derived/ion_excess.csv
Writes  figures/main/fig6_net_enclosed_charge.{pdf,png}, figures/si/figS_net_enclosed_charge_pH.{pdf,png}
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
from common import DERIVED, FIG_MAIN, FIG_SI

D = pd.read_csv(DERIVED / "ion_excess.csv")
ZC = {1: "#0072B2", 2: "#009E73", 3: "#E69F00", 4: "#CC79A7"}
PROT = [
    ("lysozyme", 7, "Lysozyme, pH 7"),
    ("ribonuclease", 5, "RNase A, pH 5"),
    ("acgn", 5, r"$\alpha$-Cgn, pH 5"),
]
LS = {5.0: "-", 12.0: (0, (4, 1.6)), 30.0: (0, (1.4, 1.4))}
MK = {5.0: "o", 12.0: "^", 30.0: "s"}
MS = {5.0: 2.8, 12.0: 2.6, 30.0: 2.6}
FS_AX, FS_TK, FS_LG, FS_HD = 8.8, 7.6, 7.4, 9.0
XLAB = "nominal ionic strength (mM)"
YLAB = r"net enclosed charge $Z_{\rm enc}$ ($e$)"


def draw(ax, sub, deltas):
    """One panel: Z_enc vs nominal I, colour = valency, line style = counting domain."""
    for z in (1, 2, 3, 4):
        d = sub[sub.z == -z].sort_values("I_nominal_mM")
        if d.empty:
            continue
        for dl in deltas:
            y = d[f"Z_enc_{dl:g}"]
            e = d[f"Z_enc_err_{dl:g}"]
            ok = d.gamma_usable == "yes"
            ax.plot(d.I_nominal_mM, y, ls=LS[dl], lw=1.3 if dl == 5 else 1.0, color=ZC[z], zorder=3)
            ax.errorbar(
                d.I_nominal_mM[ok],
                y[ok],
                yerr=e[ok],
                fmt=MK[dl],
                ms=MS[dl],
                mew=0.6,
                color=ZC[z],
                mfc=(ZC[z] if dl == 5 else "white"),
                ecolor=ZC[z],
                elinewidth=0.6,
                capsize=1.2,
                ls="none",
                zorder=4,
            )
            if (~ok).any():
                ax.plot(
                    d.I_nominal_mM[~ok],
                    y[~ok],
                    MK[dl],
                    ms=MS[dl],
                    mew=0.6,
                    color=ZC[z],
                    mfc="white",
                    alpha=0.45,
                    zorder=4,
                )
    ax.axhline(0, color="0.35", lw=1.0, ls=(0, (5, 2)), zorder=2)
    ax.set_xscale("log")
    ax.tick_params(labelsize=FS_TK, length=3, width=0.7, direction="out")


# ------------------------------- main figure -------------------------------
CH_D = [5.0, 30.0]
fig, ax = plt.subplots(1, 3, figsize=(183 * MM, 82 * MM), sharey=True)
for j, (p, ph, lab) in enumerate(PROT):
    b = ax[j]
    remove_spines(b)
    sub = D[(D.protein == p) & (D.pH == ph)]
    draw(b, sub, CH_D)
    b.set_xlabel(XLAB, fontsize=FS_AX)
    b.set_title(r"$\bf{" + "ABC"[j] + r"}$  " + lab, fontsize=FS_HD, pad=3, loc="left")
    zp = sub.Z_p.iloc[0]
    b.text(
        0.03,
        0.06,
        f"$Z_p$ = +{zp:.2f}",
        transform=b.transAxes,
        ha="left",
        va="bottom",
        fontsize=FS_LG,
        color="0.35",
    )
    if j == 0:
        b.set_ylabel(YLAB, fontsize=FS_AX)
    b.set_box_aspect(1.0)


def blank(text):
    """Invisible legend entry used as a sub-heading."""
    return mlines.Line2D([], [], ls="none", marker="none", label=text)


hz = [mlines.Line2D([], [], color=ZC[z], lw=1.6, label=f"$-{z}$") for z in (1, 2, 3, 4)]
hd = [
    mlines.Line2D(
        [],
        [],
        color="0.35",
        ls=LS[d_],
        lw=1.2,
        marker=MK[d_],
        ms=MS[d_],
        mew=0.6,
        mfc=("0.35" if d_ == 5 else "white"),
        label=f"{d_:g} Å",
    )
    for d_ in CH_D
]
fig.legend(
    handles=[blank("anion charge")] + hz + [blank("counting domain")] + hd,
    frameon=False,
    fontsize=FS_LG,
    ncol=8,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.0),
    handlelength=1.7,
    columnspacing=1.0,
    handletextpad=0.4,
)
fig.tight_layout(rect=[0.004, 0.085, 1, 0.99])
fig.subplots_adjust(wspace=0.10)
fig.savefig(FIG_MAIN / "fig6_net_enclosed_charge.pdf")
fig.savefig(FIG_MAIN / "fig6_net_enclosed_charge.png", dpi=600)
plt.close(fig)
print("wrote fig_net_enclosed_charge")

# ------------------------------- SI figure: pH x protein -------------------------------
SI_D = [5.0, 12.0, 30.0]
fig, ax = plt.subplots(3, 3, figsize=(183 * MM, 172 * MM), sharex=True, sharey="row")
for i, ph in enumerate([5, 7, 9]):
    for j, (p, _, plab) in enumerate(PROT):
        b = ax[i][j]
        remove_spines(b)
        draw(b, D[(D.protein == p) & (D.pH == ph)], SI_D)
        zp = D[(D.protein == p) & (D.pH == ph)].Z_p.iloc[0]
        b.text(
            0.03,
            0.06,
            f"$Z_p$ = +{zp:.2f}",
            transform=b.transAxes,
            ha="left",
            va="bottom",
            fontsize=FS_LG - 0.6,
            color="0.35",
        )
        b.text(
            0.03,
            0.965,
            r"$\bf{" + "ABCDEFGHI"[3 * i + j] + r"}$",
            transform=b.transAxes,
            va="top",
            fontsize=FS_HD,
        )
        if i == 0:
            b.set_title(plab.split(",")[0], fontsize=FS_HD, pad=4)
        if i == 2:
            b.set_xlabel(XLAB, fontsize=FS_AX)
        if j == 0:
            b.set_ylabel(f"pH {ph}\n" + YLAB, fontsize=FS_AX)
hd = [
    mlines.Line2D(
        [],
        [],
        color="0.35",
        ls=LS[d_],
        lw=1.2,
        marker=MK[d_],
        ms=MS[d_],
        mew=0.6,
        mfc=("0.35" if d_ == 5 else "white"),
        label=f"{d_:g} Å",
    )
    for d_ in SI_D
]
fig.legend(
    handles=[blank("anion charge")] + hz + [blank("counting domain")] + hd,
    frameon=False,
    fontsize=FS_LG,
    ncol=9,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.0),
    handlelength=1.7,
    columnspacing=1.0,
    handletextpad=0.4,
)
fig.tight_layout(rect=[0, 0.045, 1, 1])
fig.subplots_adjust(hspace=0.13, wspace=0.13)
fig.savefig(FIG_SI / "figS_net_enclosed_charge_pH.pdf")
fig.savefig(FIG_SI / "figS_net_enclosed_charge_pH.png", dpi=600)
plt.close(fig)
print("wrote fig_zenc_ph_si")
