#!/usr/bin/env python3
"""SI figure: whole-protein anion excess at three counting distances.

Rows delta = 1, 5 and 30 A beyond contact; columns WT lysozyme pH 7, RNase A pH 5, alpha-Cgn pH 5;
colour = anion valency. The quantity is Faunus's preferential excess
Gamma_-(delta) = <N_-(delta)> - c_- Vol(D(delta)), with its recorded block errors. delta is the gap
beyond contact (sigma_i/2 + r_lig, r_lig = 2.0 A), so the rows are three domain sizes on one surface.
x = nominal ionic strength of the added salt, I = C_s |z|(|z|+1)/2. Conditions flagged MARGINAL are
drawn open.

Reads   data/derived/ion_excess.csv
Writes  figures/si/figS_anion_excess_distance.{pdf,png}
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
from common import DERIVED, FIG_SI

OUT = FIG_SI
ZC = {1: "#0072B2", 2: "#009E73", 3: "#E69F00", 4: "#CC79A7"}
PROT = [
    ("lysozyme", 7, "Lysozyme, pH 7"),
    ("ribonuclease", 5, "RNase A, pH 5"),
    ("acgn", 5, r"$\alpha$-Cgn, pH 5"),
]
DELTAS = [1, 5, 30]
FS_AX, FS_TK, FS_LG, FS_LT, FS_HD = 9.0, 7.6, 7.4, 10.0, 9.2

D = pd.read_csv(DERIVED / "ion_excess.csv")
D = D[[ph == dict(lysozyme=7, ribonuclease=5, acgn=5)[p] for p, ph in zip(D.protein, D.pH)]].copy()
gcols = [f"gamma_anion_{d}" for d in DELTAS]
lo = min(D[c].min() for c in gcols)
hi = max(D[c].max() for c in gcols)
pad = 0.07 * (hi - lo)
YL = (lo - pad, hi + pad)  # one common vertical scale for all nine panels
XL = (D.I_nominal_mM.min() * 0.65, D.I_nominal_mM.max() * 1.5)

fig, ax = plt.subplots(3, 3, figsize=(183 * MM, 158 * MM), sharex=True, sharey=True)
for r, dl in enumerate(DELTAS):
    for j, (p, ph, lab) in enumerate(PROT):
        a = ax[r][j]
        remove_spines(a)
        a.axhline(0, color="0.65", lw=0.7, zorder=0)
        for z in (1, 2, 3, 4):
            t = D[(D.protein == p) & (D.z == -z)].sort_values("I_nominal_mM")
            ok = t[t.gamma_usable == "yes"]
            bad = t[t.gamma_usable != "yes"]
            a.errorbar(
                t.I_nominal_mM,
                t[f"gamma_anion_{dl}"],
                yerr=t[f"gamma_anion_err_{dl}"],
                color=ZC[z],
                lw=1.3,
                elinewidth=0.6,
                capsize=1.3,
                marker="",
                zorder=2,
            )
            a.plot(
                ok.I_nominal_mM, ok[f"gamma_anion_{dl}"], "o", ms=3.2, mfc=ZC[z], mec=ZC[z], mew=0.7, zorder=3
            )
            if len(bad):
                a.plot(
                    bad.I_nominal_mM,
                    bad[f"gamma_anion_{dl}"],
                    "o",
                    ms=3.2,
                    mfc="white",
                    mec=ZC[z],
                    mew=0.9,
                    zorder=4,
                )
        a.set_xscale("log")
        a.set_xlim(*XL)
        a.set_ylim(*YL)
        a.tick_params(labelsize=FS_TK, length=3, width=0.7)
        a.text(
            0.0,
            1.012,
            "ABCDEFGHI"[r * 3 + j],
            transform=a.transAxes,
            fontsize=FS_LT,
            fontweight="bold",
            va="bottom",
            ha="left",
        )
        if r == 0:
            a.text(0.13, 1.02, lab, transform=a.transAxes, fontsize=FS_HD, va="bottom", ha="left")
        if r == 2:
            a.set_xlabel(r"nominal ionic strength $I$ (mM)", fontsize=FS_AX, labelpad=1.5)
        if j == 0:
            a.set_ylabel(
                f"$\\delta = {dl}$ Å beyond contact\n" + r"anion excess $\Gamma_-$ (ions)", fontsize=FS_AX
            )
        else:
            a.tick_params(labelleft=False)
h = [
    mlines.Line2D([], [], color=ZC[z], lw=1.6, marker="o", ms=3.4, mew=0, label=f"−{z}") for z in (1, 2, 3, 4)
]
h2 = [
    mlines.Line2D([], [], color="0.35", lw=0, marker="o", ms=3.8, mfc="0.35", mew=0.7, label="converged"),
    mlines.Line2D(
        [], [], color="0.35", lw=0, marker="o", ms=3.8, mfc="white", mec="0.35", mew=0.9, label="marginal"
    ),
]
blank = [mlines.Line2D([], [], ls="none", label="")]
fig.legend(
    handles=h + blank + h2,
    frameon=False,
    fontsize=FS_LG,
    ncol=7,
    loc="lower center",
    bbox_to_anchor=(0.5, -0.004),
    handlelength=1.6,
    columnspacing=1.4,
    title="anion valency                                            ion-excess usability",
    title_fontsize=FS_LG,
)
fig.tight_layout(rect=[0, 0.045, 1, 1])
fig.subplots_adjust(hspace=0.13, wspace=0.07)
fig.savefig(OUT / "figS_anion_excess_distance.pdf")
fig.savefig(OUT / "figS_anion_excess_distance.png", dpi=600)
plt.close(fig)
print(
    f"common y-scale {YL[0]:.2f} .. {YL[1]:.2f} ions; {len(D)} conditions; "
    f"{(D.gamma_usable!='yes').sum()} marginal"
)
print("wrote figS_anion_excess_distance.{pdf,png}")
