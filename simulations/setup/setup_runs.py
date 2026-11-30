#!/usr/bin/env python3
"""
Generate single-protein ion-binding runs for faunus 3.0.0-beta.2.

Covers lysozyme (2CDS), ribonuclease A (5RSA) and chymotrypsinogen (2CGA),
each as wild type plus the position-matched ARG and LYS variants, swept over
pH, salt concentration and anion valency.

    python3 setup_runs.py --out ~/scratch/ion_binding
    python3 setup_runs.py --out /mnt/e/ion_binding --box 200 --dry-run

The ion-count arithmetic is carried over unchanged from setup_all.ipynb so
that results remain comparable with the existing campaign.
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import math
import os
import shutil
import sys
from pathlib import Path

try:
    from jinja2 import Environment, FileSystemLoader, StrictUndefined
except ImportError:
    sys.exit("jinja2 is required:  pip install jinja2")

NA = 6.02214076e23
HERE = Path(__file__).resolve().parent

# --------------------------------------------------------------------------
# protein registry.  Zp values are taken verbatim from setup_all.ipynb;
# the ARG/LYS variants inherit the wild-type charge because an Arg<->Lys swap
# preserves the formal net charge.
# --------------------------------------------------------------------------
PROTEINS = {
    "lysozyme": {
        "label": "Lysozyme",
        "stem": "2CDS",
        "Rp": 13.21,
        "Zp": {5: 8.97, 7: 7.90, 9: 6.31},
        # wild-type structures live in differently-named folders per pH
        "wt_dir": {5: "lysozyme_ph5", 7: "lysozyme_ph7", 9: "lysozyme_ph9"},
        "wt_file": {5: "2CDS_ph5.xyz", 7: "2CDS.xyz", 9: "2CDS_ph9.xyz"},
    },
    "ribonuclease": {
        "label": "Ribonuclease A",
        "stem": "5RSA",
        "Rp": 13.0,
        "Zp": {5: 7.80, 7: 4.25, 9: 2.17},
        "wt_dir": {5: "ribonuclease_ph5", 7: "ribonuclease_ph7", 9: "ribonuclease_ph9"},
        "wt_file": {5: "5RSA_ph5.xyz", 7: "5RSA.xyz", 9: "5RSA_ph9.xyz"},
    },
    "acgn": {
        "label": "Chymotrypsinogen A",
        "stem": "2CGA",
        "Rp": 13.69,
        "Zp": {5: 7.12, 7: 4.50, 9: 2.32},
        "wt_dir": {5: "acgn_ph5", 7: "acgn_ph7", 9: "acgn_ph9"},
        "wt_file": {5: "2CGA_ph5.xyz", 7: "2CGA.xyz", 9: "2CGA_ph9.xyz"},
    },
    # Human serum albumin (1AO6). NOTE: pI ~4.7, so unlike the other three this
    # protein is NET NEGATIVE at the pH studied -- anions are repelled and the
    # neutralising counter-ions are cations. 793 beads (vs ~161), Rg 27 A, and
    # 82 basic sites for the ARG/LYS swap (vs ~17 in lysozyme).
    "hsa": {
        "label": "Human Serum Albumin",
        "stem": "1AO6",
        "Rp": 27.21,
        "Zp": {6: -5.41, 7: -11.98},
        "wt_dir": {6: "hsa_twobody", 7: "hsa_twobody"},
        "wt_file": {6: "1AO6_ph6.xyz", 7: "1AO6_ph7.xyz"},
    },
}

VARIANTS = ["WT", "ARG", "LYS"]

# residue types to resolve radially.  ARG/LYS are the comparison of interest;
# ASP/GLU/HIS give the counter-signed and partially-titrated references.
RESIDUES = ["ARG", "LYS", "ASP", "GLU", "HIS"]
# virtual sites carrying the formal charge in the cgkitten "multi" model
CHARGE_SITES = ["N1", "N2", "O1", "O2"]


ASSETS = HERE.parent / "structures" / "cg_models"   # repository layout


def structure_source(protein: str, variant: str, ph: int) -> Path | None:
    """Locate the coarse-grained .xyz. The bundled assets/ directory makes this
    tree self-contained, so it can be copied to a cluster unchanged."""
    cand = ASSETS / f"{protein}_{variant}_ph{ph}.xyz"
    if cand.exists():
        return cand
    return None


def residues_present(xyz: Path, wanted: list[str]) -> list[str]:
    """Only request RDFs for residue types this structure actually contains --
    an ARG mutant has no LYS, and its topology does not define one."""
    seen = {ln.split()[0] for ln in xyz.read_text().splitlines()[2:] if ln.strip()}
    return [r for r in wanted if r in seen]


def topology_source(protein: str, variant: str, ph: int) -> Path | None:
    """Any run directory's topology.yaml for this protein/variant/pH."""
    info = PROTEINS[protein]
    cand = ASSETS / f"{protein}_{variant}_ph{ph}.topology.yaml"
    if cand.exists():
        return cand
    return None


def counter_ions(zp: float, z: int, box: float, cs: float) -> tuple[int, int, int]:
    """Bulk salt plus neutralising excess.  Verbatim from setup_all.ipynb."""
    v_litres = box ** 3 * 1e-27
    q_total = int(round(zp))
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


def debye_length(n_cat: int, n_an: int, z: int, box: float) -> float:
    """Debye screening length in Angstrom from the ACTUAL ion counts."""
    v_litres = box ** 3 * 1e-27
    c_cat = n_cat / (NA * v_litres)
    c_an = n_an / (NA * v_litres)
    ionic = 0.5 * (c_cat * 1 ** 2 + c_an * z ** 2)
    if ionic <= 0:
        return float("inf")
    # lambda_D = 3.04 A / sqrt(I[M]) for water at 298.15 K, eps_r = 80
    return 3.04 / math.sqrt(ionic)


# measured, faunus main, one core: seconds per MC step vs ion count.
# From runs of 500/2000/8000 steps on the 1207-ion system: ~63-66 ms/step, flat.
def seconds_per_step(n_ions: int) -> float:
    return 5.326e-5 * n_ions + 2.26e-3


def budget_steps(n_ions: int, fit_hours: float, cap: int) -> int:
    """Largest step count (rounded to 1000) that fits in fit_hours on one core."""
    fit = int(fit_hours * 3600 / seconds_per_step(n_ions))
    return max(1000, min(cap, (fit // 1000) * 1000))


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, type=Path, help="campaign root directory")
    p.add_argument("--box", type=float, default=200.0,
                   help="cubic cell edge in Angstrom (default 200, matching the method paper)")
    p.add_argument("--proteins", nargs="+", default=list(PROTEINS), choices=list(PROTEINS))
    p.add_argument("--variants", nargs="+", default=VARIANTS, choices=VARIANTS)
    p.add_argument("--ph", nargs="+", type=int, default=[5, 7, 9])
    p.add_argument("--cs", nargs="+", type=float,
                   default=[0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.05])
    p.add_argument("--valency", nargs="+", type=int, default=[1, 2, 3, 4])
    p.add_argument("--steps", type=int, default=None,
                   help="fixed MC steps for every run. Omit to size each run to --fit-hours "
                        "instead (recommended: faunus has no mid-run checkpoint, so a run must "
                        "finish inside one job).")
    p.add_argument("--fit-hours", type=float, default=5.5,
                   help="when --steps is omitted, give each run as many steps as fit in this "
                        "many core-hours, capped at --max-steps. Keep below the slurm walltime.")
    p.add_argument("--max-steps", type=int, default=500000,
                   help="cap on adaptive steps; beyond this more sampling is not needed")
    p.add_argument("--shell-max", type=float, default=30.0,
                   help="largest delta of the Gamma ladder, A (must be a multiple of resolution)")
    p.add_argument("--shell-resolution", type=float, default=0.5)
    p.add_argument("--equil-steps", type=int, default=5000,
                   help="equilibration steps run before production (no analysis); "
                        "analyses otherwise sample the random starting configuration")
    p.add_argument("--frames", type=int, default=0,
                   help="ion-trajectory frames; 0 = none. Gamma no longer needs a trajectory, "
                        "so only set this if you also want the bridging analyses.")
    p.add_argument("--trajectory", choices=["both", "anions"], default="both",
                   help="write both ion species or anions only (halves disk)")
    p.add_argument("--seed", type=int, default=None,
                   help="fixed RNG seed; omit for hardware entropy")
    p.add_argument("--walltime-hours", type=int, default=12,
                   help="SLURM walltime written into each run.slurm. Must exceed the longest "
                        "run: faunus has no mid-run checkpoint. 12 h clears the 9.3 h worst case.")
    p.add_argument("--partition", default="serial")
    p.add_argument("--faunus", default="faunus-main", help="path to the faunus binary on the cluster")
    p.add_argument("--dry-run", action="store_true", help="report only, write nothing")
    args = p.parse_args()

    env = Environment(loader=FileSystemLoader(str(HERE)), undefined=StrictUndefined,
                      trim_blocks=True, lstrip_blocks=True)
    template = env.get_template("template_single.yaml.j2")
    stamp = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")

    rows, missing, written = [], [], 0

    for protein in args.proteins:
        info = PROTEINS[protein]
        for variant in args.variants:
            for ph in args.ph:
                src = structure_source(protein, variant, ph)
                top = topology_source(protein, variant, ph)
                if src is None or not src.exists():
                    missing.append(f"{protein}/{variant}/pH{ph}: structure .xyz not found")
                    continue
                if top is None or not top.exists():
                    missing.append(f"{protein}/{variant}/pH{ph}: topology.yaml not found")
                    continue

                residues_here = residues_present(src, RESIDUES)
                zp = info["Zp"][ph]
                folder = args.out / f"{protein}_{variant}_ph{ph}"

                for cs in args.cs:
                    for z in args.valency:
                        n_cat, n_an, n_salt = counter_ions(zp, z, args.box, cs)
                        lam = debye_length(n_cat, n_an, z, args.box)
                        run = folder / f"single-{protein}_{variant}_ph{ph}-Cs{cs}-anion{z}"

                        n_ions = n_cat + n_an
                        steps = (args.steps if args.steps is not None
                                 else budget_steps(n_ions, args.fit_hours, args.max_steps))
                        est_h = steps * seconds_per_step(n_ions) / 3600

                        # move budgets scale with the ion population so that the
                        # per-particle sampling rate stays roughly constant.
                        n_an_pref = max(8, min(4 * n_an, 200))
                        n_cat_pref = max(8, min(n_cat, 200))

                        ctx = dict(
                            protein_label=info["label"], variant=variant, ph=ph, cs=cs, z=z,
                            structure=src.name, box=f"{args.box:.1f}",
                            n_cat=n_cat, n_an=n_an, n_salt=n_salt, debye=lam,
                            stamp=stamp,                             residues=residues_here, charge_sites=CHARGE_SITES,
                            ah_cutoff=20.0, coulomb_cutoff=1000.0,
                            rdf_resolution=0.5,
                            rdf_max_com=round(args.box / 2 - 1.0, 1),
                            rdf_max_res=50.0,
                            rdf_every=50, sdf_resolution=1.0, sdf_padding=10.0,
                            sdf_every=100, scalar_every=50,
                            widom_insertions=10, widom_every=200,
                            shell_max=args.shell_max, shell_resolution=args.shell_resolution,
                            pref_every=100, frames=args.frames,
                            faunus_commit="8ca9a97",
                            traj_every=(max(1, steps // args.frames) if args.frames else 0),
                            traj_selection=('molecule anions' if args.trajectory == 'anions'
                                            else 'molecule anions or molecule cations'),
                            steps=steps, seed=args.seed,
                            dp_bulk=40.0, dp_near=5.0, pref_offset=50.0,
                            n_cat_moves=max(4, min(n_cat // 4, 100)),
                            n_an_moves=max(4, min(n_an // 4, 100)),
                            n_an_pref=n_an_pref, n_cat_pref=n_cat_pref,
                        )

                        rows.append(dict(
                            protein=protein, variant=variant, ph=ph, Zp=zp, Cs=cs, z=z,
                            box=args.box, n_cat=n_cat, n_an=n_an, n_salt=n_salt,
                            steps=steps, est_hours=round(est_h, 2),
                            debye_A=round(lam, 2),
                            gamma_usable=("yes" if lam < (args.box / 2 - info["Rp"] - 30.0)
                                          else "MARGINAL"),
                            path=str(run),
                        ))

                        if args.dry_run:
                            continue
                        run.mkdir(parents=True, exist_ok=True)
                        (run / "input.yaml").write_text(
                            template.render(equilibration=False, **ctx))
                        if args.equil_steps > 0:
                            eq = dict(ctx, steps=args.equil_steps, frames=0)
                            (run / "equil.yaml").write_text(
                                template.render(equilibration=True, **eq))
                        shutil.copy2(top, run / "topology.yaml")
                        shutil.copy2(src, run / src.name)
                        _write_slurm(run, args, est_h)
                        written += 1

    if not args.dry_run and rows:
        args.out.mkdir(parents=True, exist_ok=True)
        man = args.out / "manifest.csv"
        with man.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        _write_submitter(args.out, rows)

    # ---- report ----------------------------------------------------------
    print(f"runs planned : {len(rows)}")
    print(f"runs written : {written}{'  (dry run)' if args.dry_run else ''}")
    marginal = [r for r in rows if r["gamma_usable"] != "yes"]
    print(f"box          : {args.box:.0f} A")
    print(f"Gamma-usable : {len(rows) - len(marginal)} / {len(rows)}"
          f"   ({len(marginal)} marginal: Debye length too long for a bulk region)")
    if rows:
        big = max(rows, key=lambda r: r["n_cat"] + r["n_an"])
        hours = sorted(r["est_hours"] for r in rows)
        steps_set = sorted({r["steps"] for r in rows})
        print(f"largest run  : {big['n_cat']} cations + {big['n_an']} anions"
              f"  ({big['protein']} Cs={big['Cs']} z={big['z']})")
        if args.steps is None:
            print(f"steps/run    : adaptive, {steps_set[0]:,}..{steps_set[-1]:,} "
                  f"(fit to {args.fit_hours} h, capped {args.max_steps:,})")
        else:
            print(f"steps/run    : {args.steps:,} (fixed)")
        print(f"longest run  : {hours[-1]:.1f} h   median {hours[len(hours)//2]:.1f} h"
              f"   total {sum(hours):,.0f} core-h")
        over = sum(1 for h in hours if h > args.fit_hours + 0.5)
        if over:
            print(f"  !! {over} run(s) exceed fit-hours+0.5 -- they may hit the walltime")
    if missing:
        print(f"\nSKIPPED ({len(missing)}) -- inputs not available:")
        for m in missing:
            print(f"  ! {m}")
    return 0


def _write_submitter(out: Path, rows: list[dict]) -> None:
    """A submit-all script: sbatch every run.slurm, optionally sharded across two
    clusters, skipping runs already finished. Sorted longest-first so the big
    tetravalent jobs enter the queue before the fast ones."""
    ordered = sorted(rows, key=lambda r: -float(r["est_hours"]))
    # store paths RELATIVE to the campaign root so the tree works on any scratch,
    # whichever cluster it was generated on.
    lines = [
        "#!/bin/bash",
        "# Usage:  ./submit_all.sh [SHARD] [OF]     e.g. ./submit_all.sh 1 2 on cluster A,",
        "#                                               ./submit_all.sh 2 2 on cluster B.",
        "# No args submits everything from one cluster. Re-run any time: finished runs",
        "# (non-empty output.yaml) and locked runs are skipped, so it doubles as a mop-up.",
        "set -euo pipefail",
        'SHARD=${1:-1}; OF=${2:-1}; i=0; n=0',
        'HERE="$(cd "$(dirname "$0")" && pwd)"',
        "for rel in \\",
    ] + [f'  "{r["path"]}" \\' for r in ordered] + [
        "; do",
        '  d="$HERE/$rel"; i=$((i+1))',
        '  [ $(( (i-1) % OF + 1 )) -eq "$SHARD" ] || continue      # this shard only',
        '  [ -d "$d" ] || { echo "missing: $rel"; continue; }',
        '  [ -s "$d/output.yaml" ] && continue                     # already done',
        '  [ -d "$d/.lock" ] && { echo "locked, skip: $rel"; continue; }',
        '  ( cd "$d" && sbatch run.slurm ) && n=$((n+1))',
        "done",
        'echo "submitted $n job(s) for shard $SHARD of $OF"',
    ]
    p = out / "submit_all.sh"
    p.write_text("\n".join(lines) + "\n")
    p.chmod(0o755)


def _write_slurm(run: Path, args, est_hours: float) -> None:
    name = run.name
    has_equil = args.equil_steps > 0
    equil = (
        "# Equilibration completes and saves state, so a re-queued job skips it.\n"
        f'if [ ! -s state.yaml ] && [ -f equil.yaml ]; then\n'
        f'    {args.faunus} -o equil_output.yaml run -i equil.yaml -s state.yaml\n'
        f'fi\n\n' if has_equil else ""
    )
    txt = f"""#!/bin/bash --login
#SBATCH -p {args.partition}
#SBATCH -J {name}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH -t {args.walltime_hours}:00:00
#SBATCH -o slurm_%j.out
#SBATCH -e slurm_%j.err

# faunus is single-threaded; keep BLAS/OpenMP from oversubscribing the core.
export OMP_NUM_THREADS=1
export RAYON_NUM_THREADS=1
set -euo pipefail
cd "{run}" || exit 1

# est {est_hours:.1f} h; walltime {args.walltime_hours} h. NOTE: faunus only checkpoints
# on clean completion, so production must finish within the walltime -- a kill restarts it.

# Shared-scratch guard: atomic mkdir so a run is never entered twice (both clusters
# see every directory). Released on exit and on slurm's pre-kill SIGTERM.
if ! mkdir .lock 2>/dev/null; then
    echo "SKIP: locked by $(cat .lock/owner 2>/dev/null || echo unknown)"; exit 0
fi
echo "${{SLURM_CLUSTER_NAME:-$(hostname)}} job ${{SLURM_JOB_ID}} $(date)" > .lock/owner
trap 'rm -rf .lock' EXIT TERM INT

{equil}{args.faunus} -o output.yaml run -i input.yaml -s state.yaml
"""
    (run / "run.slurm").write_text(txt)


if __name__ == "__main__":
    raise SystemExit(main())
