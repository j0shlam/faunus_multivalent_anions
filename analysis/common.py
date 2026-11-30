"""Paths, constants and plotting style shared by every analysis script.

All paths are relative to the repository root, so the repository can be cloned anywhere.
Raw Faunus outputs (density maps, time series) are not in git; download and unpack the Zenodo
archive to `raw/` in the repository root, or point RAW_DATA at it. Only the scripts in
analysis/derive/ need them.
"""

import os
from pathlib import Path
import matplotlib
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SIM = ROOT / "simulations"  # Faunus inputs exactly as run
PROCESSED = ROOT / "data/processed"  # small per-run Faunus outputs
DERIVED = ROOT / "data/derived"  # tables made by analysis/derive/, read by the figure scripts
EXPERIMENTAL = ROOT / "data/experimental"  # measured b22 for Figure 2; NOT distributed (see README)
SURVEY = ROOT / "data/pdb_survey"  # PDB-wide Arg/Lys accessibility survey
STRUCTURES = SIM / "structures"  # crystal structures and coarse-grained models
FIG_MAIN = ROOT / "figures/main"
FIG_SI = ROOT / "figures/si"
# Byte-reproducible outputs: matplotlib stamps PDFs with the current time unless SOURCE_DATE_EPOCH
# is set. Fixing it makes a rerun produce identical files, so `git status` shows real changes only.
os.environ.setdefault("SOURCE_DATE_EPOCH", "1767225600")  # 2026-01-01T00:00:00Z

RAW = Path(os.environ.get("RAW_DATA", ROOT / "raw"))  # unpacked Zenodo archive (derive step only)

PROTEINS = ["lysozyme", "ribonuclease", "acgn"]
MAIN_PH = {"lysozyme": 7, "ribonuclease": 5, "acgn": 5}
PHS = [5, 7, 9]
SALTS = ["0.001", "0.002", "0.005", "0.01", "0.02", "0.04", "0.05"]  # nominal added salt, mol/L
KT_KJMOL = 2.4789  # kT at 298.15 K in kJ/mol; Faunus energy files are in kJ/mol
L_BJERRUM = 7.0057  # Bjerrum length, A
MM = 1 / 25.4  # mm -> inch

for d in (DERIVED, FIG_MAIN, FIG_SI):
    d.mkdir(parents=True, exist_ok=True)


def require_raw(what="this step"):
    """Stop with a clear message if the Zenodo archive is not available."""
    if not RAW.is_dir():
        raise SystemExit(
            f"{what} needs the raw Faunus outputs from Zenodo, unpacked at {RAW} "
            f"(or set RAW_DATA). See zenodo/README.md. The figure scripts do not need them."
        )
    return RAW


# ---- house plotting style (from the authors' plot_style.py, publication variant) ----
def apply_pub_style():
    """Sans-serif, matplotlib mathtext (no LaTeX), clean spines, ticks out, no grid."""
    try:
        import scienceplots  # noqa: F401

        plt.style.use(["science", "nature"])
    except ImportError:
        pass
    matplotlib.rcParams.update(
        {
            "text.usetex": False,
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "mathtext.fontset": "dejavusans",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.top": False,
            "ytick.right": False,
            "xtick.minor.visible": False,
            "ytick.minor.visible": False,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "axes.linewidth": 0.6,
            "font.size": 7,
            "axes.grid": False,
            "savefig.dpi": 600,
            "axes.unicode_minus": True,
        }
    )


def remove_spines(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(which="both", top=False, right=False)


def panel_tag(ax, letter, title="", pad=3, fontsize=7):
    txt = r"$\bf{%s}$" % letter
    if title:
        txt += "  " + title
    ax.set_title(txt, loc="left", fontsize=fontsize, pad=pad)


def pool_multipoles(run_dir):
    """Pool Faunus MultipoleDistribution output over umbrella windows for one PMF run (kJ/mol, as written).

    Each window writes the mean of every term in bins of the protein-protein separation R (bin centres,
    width dr). A window samples a bin only as often as its walker visits it, so window means are weighted
    by the number of umbrella-histogram samples that window has inside the bin [R - dr/2, R + dr/2).
    Bins no window sampled (total weight 0) fall back to the plain mean of the window values.
    Returns (pooled DataFrame indexed by R, number of zero-weight bins)."""
    import numpy as np
    import pandas as pd

    run_dir = Path(run_dir)
    mw = pd.read_csv(run_dir / "multipole_dist_by_window.csv")
    hw = pd.read_csv(run_dir / "histogram_by_window.csv")
    dr = float(np.median(np.diff(np.sort(mw.R.unique()))))
    edges_lo = mw.R - dr / 2
    w = np.zeros(len(mw))
    for win, h in hw.groupby("window"):
        sel = (mw.window == win).to_numpy()
        if not sel.any():
            continue
        cv, cnt = h.cv.to_numpy(), h["count"].to_numpy()
        lo = edges_lo[sel].to_numpy()
        w[sel] = [cnt[(cv >= a) & (cv < a + dr)].sum() for a in lo]
    cols = [c for c in mw.columns if c not in ("window", "R")]
    mw = mw.assign(_w=w)
    out, nzero = [], 0
    for R, g in mw.groupby("R"):
        W = g._w.to_numpy()
        if W.sum() > 0:
            vals = {c: float(np.average(g[c], weights=W)) for c in cols}
        else:
            vals = {c: float(g[c].mean()) for c in cols}
            nzero += 1
        out.append(dict(R=R, **vals))
    return pd.DataFrame(out), nzero
