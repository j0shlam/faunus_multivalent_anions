#!/usr/bin/env python3
"""Rebuild the tables in data/derived from the simulation outputs.

    uv run python analysis/make_derived.py           # every step whose inputs are available
    uv run python analysis/make_derived.py --check   # also compare each rebuilt table with the
                                                     # committed one (no changes are kept)

Steps marked RAW need the Faunus density maps from Zenodo, unpacked at ./raw (or RAW_DATA=...);
without them those steps are skipped and the committed tables are used. The PDB survey itself
(analysis/derive/pdb_survey.py) queries RCSB live and is not run here; its tables are committed in
data/pdb_survey. Order matters: accessibility_table reads residue_descriptors.
"""

import argparse
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import DERIVED, RAW  # noqa: E402

STEPS = [  # (script, needs raw, tables written)
    ("b22_simulated.py", False, ["b22_simulated.csv"]),
    ("multipoles.py", False, ["multipoles.csv"]),
    ("ion_excess.py", False, ["ion_excess.csv"]),
    ("bfactor_regression.py", False, ["bfactor_effects.csv", "bfactor_perprotein.csv", "bfactor_binned.csv"]),
    ("residue_descriptors.py", True, ["residue_descriptors.csv"]),
    ("residue_populations_fig5.py", True, ["residue_populations_fig5.csv"]),
    ("residue_populations_all.py", True, ["residue_populations_all.csv"]),
    ("accessibility_table.py", False, ["accessibility_residues.csv"]),
]


def compare(new, old):
    import numpy as np
    import pandas as pd

    a, b = pd.read_csv(new), pd.read_csv(old)
    if a.shape != b.shape or list(a.columns) != list(b.columns):
        return f"shape/columns differ {a.shape} vs {b.shape}"
    num = a.select_dtypes("number").columns
    d = float(np.nanmax(np.abs(a[num].to_numpy(float) - b[num].to_numpy(float)))) if len(num) else 0.0
    txt = a.drop(columns=num).astype(str).equals(b.drop(columns=num).astype(str))
    return f"max |diff| {d:.2e}" + ("" if txt else ", text columns differ")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    have_raw = RAW.is_dir()
    backup = Path(tempfile.mkdtemp(prefix="derived_committed_"))
    if args.check:
        shutil.copytree(DERIVED, backup, dirs_exist_ok=True)
    failed = []
    try:
        for script, raw, outs in STEPS:
            if raw and not have_raw:
                print(f"skip  {script:30s} (needs raw data at {RAW})")
                continue
            t0 = time.time()
            r = subprocess.run(
                [sys.executable, str(HERE / "derive" / script)], capture_output=True, text=True
            )
            ok = r.returncode == 0
            print(f"{'ok  ' if ok else 'FAIL'}  {script:30s} {time.time()-t0:7.1f} s")
            if not ok:
                failed.append(script)
                print("      " + "\n      ".join(r.stderr.strip().splitlines()[-6:]))
            elif args.check:
                for o in outs:
                    print(f"      {o:42s} {compare(DERIVED/o, backup/o)}")
    finally:
        if args.check:  # restore the committed tables exactly
            shutil.copytree(backup, DERIVED, dirs_exist_ok=True)
        shutil.rmtree(backup, ignore_errors=True)
    if failed:
        sys.exit(f"{len(failed)} step(s) failed: {', '.join(failed)}")


if __name__ == "__main__":
    main()
