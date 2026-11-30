#!/usr/bin/env python3
"""Rebuild every manuscript and SI figure from the committed tables.

    uv run python analysis/make_figures.py              # all figures
    uv run python analysis/make_figures.py fig2 figS_pmf  # only scripts whose name contains these

Needs only this repository; the raw Zenodo data are not used. The two PyMOL renders are skipped
unless PyMOL is installed (`uv sync --extra render`); their published images are committed in
figures/si either way. Figure 2 is skipped unless data/experimental/b22_experimental.csv is supplied
(the measured b22 is not distributed here); its simulated values are in data/derived/b22_simulated.csv. Main-text figures go to figures/main, SI figures to figures/si.
"""

import importlib.util
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SCRIPTS = [
    # main text
    "fig1_pmfs.py",
    "fig2_b22.py",
    "fig4_multipoles.py",
    "fig5_residue_populations.py",
    "fig6_net_enclosed_charge.py",
    "fig7_potential_binding.py",
    "fig8_pdb_survey.py",
    # supporting information
    "figS_pmf_series.py",
    "figS_b22_vs_pH.py",
    "figS_multipoles_pH.py",
    "figS_residue_populations_all.py",
    "figS_anion_excess_distance.py",
    "figS_binding_vs_descriptors_pH.py",
    "figS_model_structures_pymol.py",
    "figS_potential_map_pymol.py",
]
PYMOL = {"figS_model_structures_pymol.py", "figS_potential_map_pymol.py"}
# Figure 2 also plots measured b22, which is not distributed with this repository (see README)
NEEDS_EXPERIMENT = {"fig2_b22.py": ROOT / "data/experimental/b22_experimental.csv"}


def main(filters):
    have_pymol = importlib.util.find_spec("pymol") is not None
    todo = [s for s in SCRIPTS if not filters or any(f in s for f in filters)]
    failed = []
    for s in todo:
        if s in PYMOL and not have_pymol:
            print(f"skip  {s:40s} (PyMOL not installed; committed image kept)")
            continue
        if s in NEEDS_EXPERIMENT and not NEEDS_EXPERIMENT[s].is_file():
            print(f"skip  {s:40s} (needs the measured b22 table, not distributed here)")
            continue
        t0 = time.time()
        r = subprocess.run([sys.executable, str(HERE / "figures" / s)], capture_output=True, text=True)
        status = "ok  " if r.returncode == 0 else "FAIL"
        print(f"{status}  {s:40s} {time.time()-t0:6.1f} s")
        if r.returncode:
            failed.append(s)
            print("      " + "\n      ".join(r.stderr.strip().splitlines()[-6:]))
    if failed:
        sys.exit(f"{len(failed)} figure script(s) failed: {', '.join(failed)}")


if __name__ == "__main__":
    main(sys.argv[1:])
