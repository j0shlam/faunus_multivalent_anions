#!/usr/bin/env python3
"""
Generate two-protein umbrella-sampling PMF runs for faunus main (8ca9a97+).

Homodimer PMFs (protein0 == protein1 == same variant) for lysozyme, ribonuclease
and chymotrypsinogen, each WT + position-matched ARG/LYS variant, across the same
pH / salt / anion-valency grid as the single-protein campaign.

    python3 setup_pmf.py --out ~/scratch/pmf --faunus ~/bin/faunus-main
    python3 setup_pmf.py --out /tmp/pmf --dry-run

Shares the assets/ structures+topologies with the single-protein tree; run
  ln -s ../ion_binding/assets assets      (or copy) first.

Window schemes are AMENDED from the old campaign (see README):
  * 40 windows (maps to a 40-core node), higher overlap than the old 32
  * ACGN: one consistent scheme across pH + more rotational sampling + longer
    drive, replacing the inconsistent width 4/4/15 hand-tuning
  * 4x the old sweeps/window in ONE run (no rerun-append that clobbers analysis)
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import math
import shutil
import sys
from pathlib import Path

try:
    from jinja2 import Environment, FileSystemLoader, StrictUndefined
except ImportError:
    sys.exit("jinja2 required: pip install jinja2")

NA = 6.02214076e23
HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent / "structures" / "cg_models"   # repository layout

# Zp per (protein, pH), from the single-protein registry (setup_all.ipynb)
PROTEINS = {
    "lysozyme":     {"label": "Lysozyme",           "Zp": {5: 8.97, 7: 7.90, 9: 6.31}},
    "ribonuclease": {"label": "Ribonuclease A",      "Zp": {5: 7.80, 7: 4.25, 9: 2.17}},
    "acgn":         {"label": "Chymotrypsinogen A",  "Zp": {5: 7.12, 7: 4.50, 9: 2.32}},
    # HSA is NET NEGATIVE (counter-ions are cations; the multivalent anion is a co-ion).
    "hsa":          {"label": "Human Serum Albumin", "Zp": {7: -11.98}},
}
VARIANTS = ["WT", "ARG", "LYS"]
RESIDUES = ["ARG", "LYS", "ASP", "GLU", "HIS"]

# Umbrella window scheme per protein. range in A (COM-COM separation).
# Lysozyme/ribonuclease: proven ranges from the old campaign, densified to 40 windows.
# ACGN: one consistent scheme across pH (was width 4/4/15) + the `hard` sampling profile.
SCHEME = {
    # windows matched to difficulty AND target cluster: easy proteins 32 (CSF3's
    # 32-core nodes), ACGN 40 (harder -> finer windows, CSF4's 40-core nodes).
    "lysozyme":     {"range": [26.0, 100.0], "width": 7.0, "hard": False, "windows": 32},
    "ribonuclease": {"range": [26.0, 70.0],  "width": 7.0, "hard": False, "windows": 32},
    # width 8 (not 6): with range [33,80] and 0.5-A snapping this yields EXACTLY 40
    # faunus windows == 40 cores. width 6 snapped spacing to 1.0 -> 42 windows, which
    # on -j 40 ran a wasted 2nd batch (umbrella.rs batches windows in groups of
    # n_threads and waits for each) -> ~2x wall time -> ACGN wall-kills. See guard below.
    "acgn":         {"range": [33.0, 80.0],  "width": 8.0, "hard": True,  "windows": 40},
    # HSA (793 beads, ~79 A, anisotropic). Range [55,140]: the LOW bound sits just above the
    # MEASURED steric wall. Two HSAs were placed at fixed COM & rotated -- energy explodes at
    # COM 50 (clash, max 5.6e6 kJ/mol) but is a flat ~15 kJ/mol from 51 A out, so ~50 A is the
    # real contact (NOT the ~79 A bbox-max guess). 55 A is 5 A clear, fully samplable, and keeps
    # the whole near-contact region. Drive is ~0.02 A/step and drive_len = steps, so the ~39 A
    # from the midpoint seed (97.5) needs ~2000 steps -- production steps:10000 covers it (early
    # tiny-steps tests failed only because the drive was starved, not sterics). width 7 -> 40
    # windows (spacing 2.0, == CSF4 40-core); pass --windows 32 for CSF3 (spacing 2.5, exact).
    # Overrides (measured): box_xy 150 (79 A protein needs box > max_dim + cutoff or self-image);
    # coulomb_cutoff 120 (physical, speed-neutral -- cost is the O(N) per-move neighbour scan);
    # n_rot 16 (rotations ~free -> crank for anisotropy); steps 50000 x20 = 1M sweeps/window.
    # 200k (steps 10000) was UNCONVERGED: PMFs non-monotonic + drift past the 120 A cutoff where
    # the force is identically zero = orientational hysteresis between windows (each window frozen
    # in a different HSA-HSA orientation), NOT statistical noise (per-window stderr was ~0.05 kT).
    # Fix = more sweeps + more rotation attempts. 800k ~ 5.6 days (200k was ~28 h) -> multicore_small
    # 7-day, safe margin (faunus writes nothing on wall-kill). Range kept: cutting past cutoff would
    # drop the low-salt tail (kappa^-1 ~30 A at I=0.01 -> still ~1 kT at 120 A).
    "hsa":          {"range": [55.0, 140.0], "width": 7.0, "hard": True,  "windows": 40,
                     "box_xy": 150.0, "coulomb_cutoff": 120.0, "n_rot": 16, "steps": 40000},
}


def structure_source(protein: str, variant: str, ph: int) -> Path | None:
    p = ASSETS / f"{protein}_{variant}_ph{ph}.xyz"
    return p if p.exists() else None


def topology_source(protein: str, variant: str, ph: int) -> Path | None:
    p = ASSETS / f"{protein}_{variant}_ph{ph}.topology.yaml"
    return p if p.exists() else None


def residues_present(xyz: Path, wanted) -> list[str]:
    seen = {ln.split()[0] for ln in xyz.read_text().splitlines()[2:] if ln.strip()}
    return [r for r in wanted if r in seen]


def counter_ions(zp: float, z: int, box_xy: float, box_z: float, cs: float):
    """Two proteins: Q_total = 2*round(Zp). Bulk 1:z salt + neutralising excess."""
    v_litres = box_xy * box_xy * box_z * 1e-27
    q_total = 2 * int(round(zp))
    n_salt = int(round(cs * NA * v_litres))
    n_cat, n_an = z * n_salt, n_salt
    if q_total > 0:
        extra_an = math.ceil(q_total / z)
        extra_cat = z * extra_an - q_total
    elif q_total < 0:
        extra_cat, extra_an = -q_total, 0
    else:
        extra_cat = extra_an = 0
    return n_cat + extra_cat, n_an + extra_an, n_salt


def window_spacing(rng, width, n_windows) -> float:
    """centres span [range0+width/2 .. range1-width/2]; n_windows of them.
    faunus requires spacing < width (overlap) and width, spacing multiples of bin_width."""
    span = (rng[1] - width / 2) - (rng[0] + width / 2)
    return span / (n_windows - 1)


def snap(value: float, bin_width: float) -> float:
    """Round to a multiple of bin_width (faunus validates width/spacing are multiples)."""
    return round(round(value / bin_width) * bin_width, 6)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--proteins", nargs="+", default=list(PROTEINS), choices=list(PROTEINS))
    p.add_argument("--variants", nargs="+", default=VARIANTS, choices=VARIANTS)
    p.add_argument("--ph", nargs="+", type=int, default=[5, 7, 9])
    p.add_argument("--cs", nargs="+", type=float,
                   default=[0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.05])
    p.add_argument("--valency", nargs="+", type=int, default=[1, 2, 3, 4])
    p.add_argument("--windows", type=int, default=None,
                   help="override windows/PMF for ALL proteins; default uses the per-protein "
                        "scheme (lyso/RNase 32 for CSF3, ACGN 40 for CSF4)")
    p.add_argument("--sweeps", type=int, default=200000,
                   help="MC sweeps per window (default 200000 = 4x the old 50000, one run)")
    # Analysis intervals are now tunable (same defaults as before -- no behaviour change).
    # Only worth raising if a run is measured to be analysis-bound: !PreferentialInteraction
    # is a Voronoi tessellation and is the expensive one.
    p.add_argument("--pref-every", type=int, default=400,
                   help="steps between Voronoi preferential-interaction (Gamma) samples")
    p.add_argument("--rdf-every", type=int, default=200,
                   help="steps between RDF samples")
    p.add_argument("--scalar-every", type=int, default=200,
                   help="steps between multipole/orientation/energy samples")
    p.add_argument("--box-xy", type=float, default=100.0)
    p.add_argument("--box-z", type=float, default=400.0)
    p.add_argument("--bin-width", type=float, default=0.5)
    p.add_argument("--force-constant", type=float, default=5.0)
    p.add_argument("--seed", type=int, default=None)
    p.add_argument("--faunus", default="faunus-main")
    p.add_argument("--allow-window-mismatch", action="store_true",
                   help="skip the windows==cores guard; needed to regenerate the July 2026 production inputs, "
                        "which predate it (faunus ran 34/38/40 windows for lysozyme/RNase/alpha-Cgn)")
    p.add_argument("--fast-ions", action=argparse.BooleanOptionalAction, default=True,
                   help="ions as one-atom molecules (atomic: false): same physics, ~3-4x faster. "
                        "--no-fast-ions reproduces the original campaign's atomic ion groups exactly.")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--append", action="store_true",
                   help="merge into an existing manifest.csv instead of overwriting it "
                        "(dedup by path) -- lets a set be built from several calls, e.g. the "
                        "z4 concentration sweep then the z1 sweep at matched ionic strength.")
    args = p.parse_args()

    if not ASSETS.is_dir():
        sys.exit(f"no assets/ dir at {ASSETS} -- symlink or copy ion_binding/assets here")

    env = Environment(loader=FileSystemLoader(str(HERE)), undefined=StrictUndefined,
                      trim_blocks=True, lstrip_blocks=True)
    template = env.get_template("template_pmf.yaml.j2")
    stamp = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")

    rows, missing, written = [], [], 0
    for protein in args.proteins:
        info = PROTEINS[protein]
        sch = SCHEME[protein]
        rng, width, hard = sch["range"], sch["width"], sch["hard"]
        # per-protein overrides (HSA needs a bigger box, physical cutoff, more rotation,
        # and far fewer sweeps); everything else falls back to the CLI defaults.
        box_xy_p = sch.get("box_xy", args.box_xy)
        coulomb_p = sch.get("coulomb_cutoff", 1000.0)
        n_rot_p = sch.get("n_rot", 6 if hard else 2)
        steps_p = sch.get("steps", args.sweeps)
        n_windows = args.windows or sch["windows"]
        width = snap(width, args.bin_width)
        spacing = snap(window_spacing(rng, width, n_windows), args.bin_width)
        if spacing <= 0 or spacing >= width:
            sys.exit(f"{protein}: bad window geometry (spacing {spacing} vs width {width}); "
                     f"reduce --windows or widen range")
        # GUARD: faunus derives the ACTUAL window count from range/width/spacing AFTER our
        # 0.5-A snapping, and that can exceed n_windows (snapping shortens spacing). Windows
        # MUST be <= the -j core count or umbrella runs a wasted extra batch (umbrella.rs
        # batches windows in groups of n_threads and waits for each), ~doubling wall time --
        # this silently gave ACGN 42 windows on -j 40 and wall-killed the whole set. Pin it.
        center_span = (rng[1] - width / 2) - (rng[0] + width / 2)
        derived = int(center_span / spacing + 1e-9) + 1   # int()==floor for positives, as faunus does
        if derived != n_windows and not args.allow_window_mismatch:
            sys.exit(f"{protein}: geometry yields {derived} faunus windows but n_windows="
                     f"{n_windows} (snapping set spacing={spacing} over center-span={center_span:.1f}). "
                     f"Windows must equal the -j core count -- adjust range/width so they match "
                     f"(e.g. widen `width` or trim `range`), or the run batches and ~2x's its wall.")
        overlap_pct = round(100 * (width - spacing) / width)

        for variant in args.variants:
            for ph in args.ph:
                src = structure_source(protein, variant, ph)
                top = topology_source(protein, variant, ph)
                if not src or not top:
                    missing.append(f"{protein}/{variant}/pH{ph}")
                    continue
                res_here = residues_present(src, RESIDUES)
                zp = info["Zp"][ph]
                folder = args.out / f"{protein}_{variant}_ph{ph}"

                for cs in args.cs:
                    for z in args.valency:
                        n_cat, n_an, n_salt = counter_ions(zp, z, box_xy_p, args.box_z, cs)
                        run = folder / f"pmf-{protein}_{variant}_ph{ph}-Cs{cs}-anion{z}"

                        ctx = dict(
                            protein_label=info["label"], variant=variant, ph=ph, cs=cs, z=z,
                            structure=src.name, residues=res_here,
                            range0=rng[0], range1=rng[1], width=width, spacing=spacing,
                            n_windows=n_windows, bin_width=args.bin_width,
                            force_constant=args.force_constant,
                            box_xy=box_xy_p, box_z=args.box_z,
                            seed_sep=round((rng[0] + rng[1]) / 2, 1),
                            n_cat=n_cat, n_an=n_an,
                            ah_cutoff=20.0, coulomb_cutoff=coulomb_p,
                            rdf_resolution=0.5, rdf_max=round(args.box_z / 4, 1), rdf_max_res=40.0,
                            rdf_every=args.rdf_every, scalar_every=args.scalar_every,
                            shell_max=12.0, shell_resolution=0.5, pref_every=args.pref_every,
                            sweeps=steps_p, seed=args.seed,
                            # ACGN ("hard") gets more rotational sampling + smaller, more
                            # frequent rotations; the others keep the proven settings.
                            dprot=(0.3 if hard else 0.3),
                            n_rot=n_rot_p,
                            dp_prot=3.0, dp_bulk=40.0, dp_near=5.0, pref_offset=50.0,
                            # Move repeats: anchored to the OLD campaign (10/10/28/10 per
                            # sweep, proven timings) with only MILD scaling and hard caps.
                            # The previous n_cat//4-capped-at-100 form made a heavy sweep
                            # ~6x the work of a light one (3100 vs 276 moves), which is what
                            # blew the walltime -- cost must not balloon with salt.
                            n_cat_moves=max(10, min(n_cat // 40, 20)),
                            n_an_moves=max(10, min(n_an // 10, 20)),
                            n_an_pref=max(28, min(2 * n_an, 56)),
                            n_cat_pref=max(10, min(n_cat // 10, 20)),
                            stamp=stamp,
                            fast_ions=args.fast_ions,
                        )
                        rows.append(dict(protein=protein, variant=variant, ph=ph, Zp=zp,
                                         Cs=cs, z=z, n_cat=n_cat, n_an=n_an,
                                         windows=n_windows, width=width, spacing=spacing,
                                         overlap_pct=overlap_pct, sweeps=steps_p,
                                         path=str(run)))
                        if args.dry_run:
                            continue
                        run.mkdir(parents=True, exist_ok=True)
                        (run / "input.yaml").write_text(template.render(**ctx))
                        shutil.copy2(top, run / "topology.yaml")
                        shutil.copy2(src, run / src.name)
                        written += 1

    if not args.dry_run and rows:
        args.out.mkdir(parents=True, exist_ok=True)
        man = args.out / "manifest.csv"
        # --append merges into an existing manifest (dedup by path) so a set built from
        # several calls -- e.g. the z4 sweep then the z1 sweep at matched ionic strength --
        # ends up in ONE manifest. Without it, the second call would overwrite the first.
        if args.append and man.is_file():
            existing = list(csv.DictReader(man.open()))
            seen = {r["path"] for r in rows}
            rows = [r for r in existing if r["path"] not in seen] + rows
        with man.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader(); w.writerows(rows)

    print(f"PMF runs planned : {len(rows)}")
    print(f"runs written     : {written}{'  (dry run)' if args.dry_run else ''}")
    for protein in args.proteins:
        sch = SCHEME[protein]
        nw = args.windows or sch["windows"]
        w = snap(sch["width"], args.bin_width)
        sp = snap(window_spacing(sch["range"], w, nw), args.bin_width)
        ov = round(100 * (w - sp) / w)
        tag = "  [ACGN: +rotation, +overlap, CSF4]" if sch["hard"] else "  [CSF3]"
        print(f"  {protein:13s} range {sch['range'][0]:.0f}-{sch['range'][1]:.0f} A  "
              f"width {w}  spacing {sp}  overlap {ov}%  x{nw} windows{tag}")
    print(f"  sweeps/window : {args.sweeps:,}  ({args.sweeps/50000:.0f}x the old 50,000)")
    if missing:
        print(f"\nSKIPPED ({len(missing)}): " + ", ".join(missing[:8])
              + (" ..." if len(missing) > 8 else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
