#!/usr/bin/env python3
"""SI figure: anion population per Arg and per Lys residue for all 252 WT conditions.

Rows = anion valency (-1 to -4), columns = protein, line style = pH. Same estimator as Figure 5 (delta = 1 A,
power-tessellation assignment). Plotting only.

Reads   data/derived/residue_populations_all.csv (from analysis/derive/residue_populations_all.py)
Writes  figures/si/figS_residue_populations_all.{pdf,png}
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
AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
PROT = [("lysozyme", "Lysozyme"), ("ribonuclease", "RNase A"), ("acgn", r"$\alpha$-Cgn")]
PHS = [5, 7, 9]
ZS = [1, 2, 3, 4]
CSS = ["0.001", "0.002", "0.005", "0.01", "0.02", "0.04", "0.05"]
DELTA = 1.0
KNN = 24
ARGC, LYSC = "#d62728", "#1f77b4"
PHLS = {5: "-", 7: (0, (4, 1.6)), 9: (0, (1.4, 1.4))}
FS_AX, FS_TK, FS_LG, FS_HD = 8.4, 7.0, 7.0, 8.6

D = pd.read_csv(DERIVED / "residue_populations_all.csv")  # from analysis/derive/residue_populations_all.py

fig, ax = plt.subplots(4, 3, figsize=(183 * MM, 190 * MM), sharex=True)
for r, z in enumerate(ZS):
    for j, (p, lab) in enumerate(PROT):
        a = ax[r][j]
        remove_spines(a)
        for ph in PHS:
            t = D[(D.protein == p) & (D.z == -z) & (D.pH == ph)].sort_values("I_mM")
            if not len(t):
                continue
            a.plot(t.I_mM, t.arg, ls=PHLS[ph], color=ARGC, lw=1.2, marker="o", ms=2.6, mew=0)
            a.plot(t.I_mM, t.lys, ls=PHLS[ph], color=LYSC, lw=1.2, marker="s", ms=2.4, mew=0)
        a.set_xscale("log")
        a.set_ylim(bottom=0)
        a.tick_params(labelsize=FS_TK, length=3, width=0.7)
        if r == 0:
            a.set_title(lab, fontsize=FS_HD, pad=4)
        if r == 3:
            a.set_xlabel("ionic strength $I$ (mM)", fontsize=FS_AX)
        if j == 0:
            a.set_ylabel(r"$N_{\rm bound}$ per residue" + f"\n$z=-{z}$", fontsize=FS_AX)
h = [
    mlines.Line2D([], [], color=ARGC, marker="o", ms=3.2, lw=1.3, label="Arg"),
    mlines.Line2D([], [], color=LYSC, marker="s", ms=3.0, lw=1.3, label="Lys"),
] + [mlines.Line2D([], [], color="0.35", ls=PHLS[ph], lw=1.3, label=f"pH {ph}") for ph in PHS]
fig.legend(
    handles=h,
    frameon=False,
    fontsize=FS_LG,
    ncol=5,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.002),
    handlelength=2.0,
    columnspacing=1.6,
)
fig.tight_layout(rect=[0, 0.042, 1, 1])
fig.subplots_adjust(hspace=0.16, wspace=0.26)
fig.savefig(OUT / "figS_residue_populations_all.pdf")
fig.savefig(OUT / "figS_residue_populations_all.png", dpi=600)
print("wrote figS_residue_populations_all")
print(D.groupby(["protein", "pH"]).size().to_string())
