#!/usr/bin/env python3
"""SI figures: mean protein-protein multipole energies for all 252 WT conditions.

Nine figures, protein x term (U_qmu, U_mumu, U_qTheta); each has rows pH 5/7/9, columns anion valency
-1 to -4, colour = added salt. Grey ticks mark separations where the truncated multipole sum differs
from the exact Coulomb energy by more than 0.5 k_BT.

Conventions, checked against the Faunus source (analysis/multipole_distribution.rs):
  * the quadrupole is the traceless Theta = (3P - tr(P) I)/2, P = sum_i q_i s_i s_i^T, about each
    protein's mass centre;
  * `exact` is the explicitly summed protein-protein Coulomb energy for the same configurations, so
    tot - exact measures truncation of the expansion, not statistical error;
  * only protein charges enter; the ions act only through the configurations sampled;
  * Faunus writes kJ/mol, converted here with k_BT = 2.4789 kJ/mol;
  * window means are pooled per 2 A separation bin without reweighting, as in Figure 4.

Reads   data/processed/pmf/*/{multipole_dist,histogram}_by_window.csv
Writes  figures/si/figS_multipole_{protein}_{id,dd,iq}.{pdf,png}, and in data/derived:
        multipoles_pH_full_precision.csv  all terms, all conditions
        multipoles_pH_coverage.csv        windows with multipole output per run
        multipoles_pH_contact_well_stats.csv  means over the contact + attractive-well range
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from matplotlib.colors import LinearSegmentedColormap
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4

from common import PROCESSED, DERIVED, FIG_SI, pool_multipoles

BASE = PROCESSED / "pmf"
OUT = FIG_SI
KT = 2.4789
SRC = {"lysozyme": "Lysozyme", "ribonuclease": "RNase A", "acgn": r"$\alpha$-Cgn"}
PHS = [5, 7, 9]
ZS = [1, 2, 3, 4]
CSS = ["0.001", "0.002", "0.005", "0.01", "0.02", "0.04", "0.05"]
TERMS = [
    ("id", "monopole–dipole", r"$U_{q\mu}$"),
    ("dd", "dipole–dipole", r"$U_{\mu\mu}$"),
    ("iq", "monopole–quadrupole", r"$U_{q\Theta}$"),
]
# contact and attractive-well bounds established for the main-text analysis (WT, fixed geometry)
REGION = {"lysozyme": (26.25, 52.25), "ribonuclease": (26.25, 46.75), "acgn": (33.25, 54.25)}
XLIM = {"lysozyme": (26, 82), "ribonuclease": (26, 70), "acgn": (33, 80)}
ZCOL = {1: "#0072B2", 2: "#009E73", 3: "#E69F00", 4: "#CC79A7"}
FS_AX, FS_TK, FS_LG, FS_HD = 8.6, 7.2, 7.0, 8.8
TRUNC = 0.5  # diagnostic threshold on |mean(tot) - mean(exact)|, in kT


def rundir(p, ph, z, cs):
    return BASE / f"{p}_WT_ph{ph}" / f"pmf-{p}_WT_ph{ph}-Cs{cs}-anion{z}"


def aggregate(p, ph, z, cs):
    d = rundir(p, ph, z, cs)
    # per-window files are merged into one table per run in data/processed (window = column)
    nw = pd.read_csv(d / "histogram_by_window.csv").window.nunique()
    f = d / "multipole_dist_by_window.csv"
    if not f.is_file():
        return None, dict(n_windows=nw, n_multipole=0)
    mw = pd.read_csv(f)
    df, _ = pool_multipoles(d)  # sample-weighted over windows, as analysis/derive/multipoles.py
    fs = range(mw.window.nunique())
    for c in ("ii", "id", "dd", "iq", "tot", "exact"):
        if c in df:
            df[c] /= KT
    df["trunc_abs"] = (df["tot"] - df["exact"]).abs()
    return df, dict(n_windows=nw, n_multipole=len(fs))


t0 = time.time()
rows, manifest = [], []
for p in SRC:
    for ph in PHS:
        for z in ZS:
            for cs in CSS:
                df, meta = aggregate(p, ph, z, cs)
                manifest.append(
                    dict(
                        protein=p,
                        pH=ph,
                        z=-z,
                        Cs_nominal_M=float(cs),
                        run_exists=rundir(p, ph, z, cs).is_dir(),
                        **meta,
                        complete=bool(meta["n_multipole"] == meta["n_windows"] and meta["n_windows"] > 0),
                        n_R_bins=(0 if df is None else len(df)),
                    )
                )
                if df is None:
                    continue
                df = df.assign(protein=p, pH=ph, z=-z, Cs_nominal_M=float(cs))
                rows.append(df)
    print(f"  {p:13s} aggregated ({time.time()-t0:.0f} s)", flush=True)
D = pd.concat(rows, ignore_index=True)
MAN = pd.DataFrame(manifest)
MAN.to_csv(DERIVED / "multipoles_pH_coverage.csv", index=False)
D.rename(
    columns={
        "id": "Uqmu_kT",
        "dd": "Umumu_kT",
        "iq": "UqTheta_kT",
        "ii": "Uqq_kT",
        "tot": "tot_kT",
        "exact": "exact_kT",
        "trunc_abs": "trunc_abs_kT",
    }
).to_csv(DERIVED / "multipoles_pH_full_precision.csv", index=False)
print(
    f"\ncoverage: {int(MAN.n_multipole.gt(0).sum())}/{len(MAN)} conditions have multipole output; "
    f"{int(MAN.complete.sum())} complete (all windows)"
)
inc = MAN[(MAN.n_multipole > 0) & (~MAN.complete)]
if len(inc):
    print("partial window coverage:")
    print(inc[["protein", "pH", "z", "Cs_nominal_M", "n_windows", "n_multipole"]].to_string(index=False))
miss = MAN[MAN.n_multipole == 0]
print(f"missing outputs: {len(miss)}" + ("" if len(miss) == 0 else "\n" + miss.to_string(index=False)))

# ---- condition-level statistics over contact+well ----
st = []
for p in SRC:
    lo, hi = REGION[p]
    for ph in PHS:
        for z in ZS:
            for cs in CSS:
                s = D[(D.protein == p) & (D.pH == ph) & (D.z == -z) & (np.isclose(D.Cs_nominal_M, float(cs)))]
                if s.empty:
                    continue
                w = s[(s.R >= lo) & (s.R <= hi)]
                st.append(
                    dict(
                        protein=p,
                        pH=ph,
                        z=-z,
                        Cs_mM=float(cs) * 1000,
                        n_bins=len(w),
                        mean_id=w.id.mean(),
                        mean_dd=w.dd.mean(),
                        mean_iq=w.iq.mean(),
                        min_dd=w.dd.min(),
                        max_dd=w.dd.max(),
                        frac_dd_negative=float((w.dd < 0).mean()),
                        max_trunc=w.trunc_abs.max(),
                        trunc_flag=bool(w.trunc_abs.max() > TRUNC),
                        complete=bool(
                            MAN[
                                (MAN.protein == p)
                                & (MAN.pH == ph)
                                & (MAN.z == -z)
                                & (np.isclose(MAN.Cs_nominal_M, float(cs)))
                            ].complete.iloc[0]
                        ),
                    )
                )
S = pd.DataFrame(st)
S.to_csv(DERIVED / "multipoles_pH_contact_well_stats.csv", index=False)
print(
    f"\nconditions with |tot-exact| > {TRUNC} kT somewhere in contact+well: "
    f"{int(S.trunc_flag.sum())}/{len(S)}"
)


# ------------------------------- figures -------------------------------
def ramp(base):
    return LinearSegmentedColormap.from_list("c", ["#d9d9d9", base, "#1a1a1a"])


for p, plab in SRC.items():
    for term, tname, tsym in TERMS:
        fig, ax = plt.subplots(3, 4, figsize=(183 * MM, 150 * MM), sharex="col")
        vals = D[(D.protein == p) & (D.R >= XLIM[p][0]) & (D.R <= XLIM[p][1])][term]
        pad = 0.08 * (vals.max() - vals.min())
        ylim = (vals.min() - pad, vals.max() + pad)
        for i, ph in enumerate(PHS):
            for j, z in enumerate(ZS):
                a = ax[i][j]
                remove_spines(a)
                a.axhline(0, color="0.6", lw=0.5, zorder=1)
                cmap = ramp(ZCOL[z])
                for k, cs in enumerate(CSS):
                    s = D[
                        (D.protein == p)
                        & (D.pH == ph)
                        & (D.z == -z)
                        & (np.isclose(D.Cs_nominal_M, float(cs)))
                    ].sort_values("R")
                    if s.empty:
                        continue
                    msk = (s.R >= XLIM[p][0]) & (s.R <= XLIM[p][1])
                    a.plot(
                        s.R[msk], s[term][msk], lw=1.0, color=cmap(0.15 + 0.85 * k / (len(CSS) - 1)), zorder=3
                    )
                    tr = s[msk & (s.trunc_abs > TRUNC)]
                    if len(tr):
                        a.plot(
                            tr.R,
                            np.full(len(tr), ylim[0] + 0.02 * (ylim[1] - ylim[0])),
                            "|",
                            ms=2.4,
                            color="0.55",
                            mew=0.6,
                            zorder=2,
                        )
                a.set_ylim(*ylim)
                a.set_xlim(*XLIM[p])
                a.tick_params(labelsize=FS_TK)
                if i == 0:
                    a.set_title(f"anion $-{z}$", fontsize=FS_HD, pad=3)
                if i == 2:
                    a.set_xlabel(r"$R$ (Å)", fontsize=FS_AX)
                if j == 0:
                    a.set_ylabel(f"pH {ph}\n{tsym}" + r" ($k_BT$)", fontsize=FS_AX)
                else:
                    a.tick_params(labelleft=False)
        h = [
            mlines.Line2D(
                [],
                [],
                color=ramp("#555555")(0.15 + 0.85 * k / (len(CSS) - 1)),
                lw=1.6,
                label=f"{float(c)*1000:g}",
            )
            for k, c in enumerate(CSS)
        ]
        h += [
            mlines.Line2D(
                [], [], color="0.55", marker="|", lw=0, ms=6, mew=0.8, label=f"|tot − exact| > {TRUNC} $k_BT$"
            )
        ]
        fig.legend(
            handles=h,
            frameon=False,
            fontsize=FS_LG,
            ncol=8,
            loc="lower center",
            bbox_to_anchor=(0.5, 0.0),
            handlelength=1.5,
            columnspacing=1.0,
            title="nominal added salt (mM)",
            title_fontsize=FS_LG,
        )
        fig.suptitle(f"{plab} — {tname} {tsym}", fontsize=FS_HD + 0.6, y=0.995)
        fig.tight_layout(rect=[0, 0.055, 1, 0.975])
        fig.subplots_adjust(hspace=0.12, wspace=0.10)
        fn = f"figS_multipole_{p}_{term}"
        fig.savefig(OUT / f"{fn}.pdf")
        fig.savefig(OUT / f"{fn}.png", dpi=600)
        plt.close(fig)
    print(f"  wrote 3 figures for {p}")
print(f"\ndone ({time.time()-t0:.0f} s)")
