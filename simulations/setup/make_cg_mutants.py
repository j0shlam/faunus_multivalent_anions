#!/usr/bin/env python3
"""
Build position-matched ARG/LYS variants of a coarse-grained protein.

In the cgkitten "multi" model an ARG or LYS residue is represented by a neutral
side-chain bead plus a virtual site that carries the whole formal charge.  The
two residues therefore differ only in the bead's Ashbaugh-Hatch parameters:

    residue   sigma     mass      lambda
    ARG       6.56 A    156.19    0.7408
    LYS       6.36 A    128.17    0.1381

Swapping the label alone yields a mutant with identical geometry and identical
net charge, isolating exactly the short-range contrast the method paper
attributes the ARG-over-LYS anion ranking to.  Both residue types are already
declared in topology.yaml, so no topology edit is needed.

    python3 make_cg_mutants.py 2CGA.xyz --out-dir ./structures --stem 2CGA --ph 7

Writes <stem>_ARG_ph<ph>.xyz (all LYS -> ARG) and <stem>_LYS_ph<ph>.xyz
(all ARG -> LYS).
"""

from __future__ import annotations

import argparse
from pathlib import Path


def read_xyz(path: Path) -> tuple[int, str, list[tuple[str, str]]]:
    lines = path.read_text().splitlines()
    count = int(lines[0].split()[0])
    comment = lines[1]
    beads = []
    for ln in lines[2:]:
        if not ln.strip():
            continue
        name, rest = ln.split(None, 1)
        beads.append((name, rest))
    if len(beads) != count:
        raise ValueError(f"{path}: header says {count} beads, found {len(beads)}")
    return count, comment, beads


def write_xyz(path: Path, comment: str, beads: list[tuple[str, str]]) -> None:
    out = [str(len(beads)), comment]
    out += [f"{name:<8s} {rest}" for name, rest in beads]
    path.write_text("\n".join(out) + "\n")


def mutate(beads: list[tuple[str, str]], frm: str, to: str) -> tuple[list, int]:
    new, n = [], 0
    for name, rest in beads:
        if name == frm:
            new.append((to, rest))
            n += 1
        else:
            new.append((name, rest))
    return new, n


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("source", type=Path, help="wild-type coarse-grained .xyz")
    p.add_argument("--out-dir", type=Path, default=Path("."))
    p.add_argument("--stem", required=True, help="e.g. 2CGA")
    p.add_argument("--ph", required=True, help="e.g. 7")
    args = p.parse_args()

    _, comment, beads = read_xyz(args.source)
    n_arg = sum(1 for n, _ in beads if n == "ARG")
    n_lys = sum(1 for n, _ in beads if n == "LYS")
    print(f"{args.source.name}: {len(beads)} beads, {n_arg} ARG, {n_lys} LYS")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    note = " | CG position-matched ARG/LYS swap by make_cg_mutants.py"

    arg_beads, n1 = mutate(beads, "LYS", "ARG")
    arg_path = args.out_dir / f"{args.stem}_ARG_ph{args.ph}.xyz"
    write_xyz(arg_path, comment + note, arg_beads)
    print(f"  -> {arg_path.name}: {n1} LYS->ARG, now {n_arg + n_lys} ARG / 0 LYS")

    lys_beads, n2 = mutate(beads, "ARG", "LYS")
    lys_path = args.out_dir / f"{args.stem}_LYS_ph{args.ph}.xyz"
    write_xyz(lys_path, comment + note, lys_beads)
    print(f"  -> {lys_path.name}: {n2} ARG->LYS, now 0 ARG / {n_arg + n_lys} LYS")

    # geometry and charge-site invariance check
    for path in (arg_path, lys_path):
        _, _, out = read_xyz(path)
        assert len(out) == len(beads), f"{path}: bead count changed"
        assert all(a[1] == b[1] for a, b in zip(out, beads)), f"{path}: coordinates changed"
        basic = {"ARG", "LYS"}
        assert all(a[0] == b[0] for a, b in zip(out, beads)
                   if b[0] not in basic), f"{path}: a non-ARG/LYS bead was altered"
    print("  checks passed: coordinates and all other bead types unchanged")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
