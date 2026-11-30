#!/usr/bin/env python3
"""
Is lysozyme atypical? Survey ARG vs LYS solvent exposure across a NON-REDUNDANT
set of folded proteins from the PDB, and locate our three proteins in that
distribution.

Set definition (RCSB search API): X-ray, resolution <= 2.0 A, 80-400 residues,
30% sequence-identity cluster REPRESENTATIVES -- so families are not over-counted.

Per Arg/Lys residue we record, on the ISOLATED CHAIN (monomer surface, matching
how we treated 2CDS/5RSA/2CGA):
  * sasa_residue   whole-residue SASA (A^2)
  * rsa            residue SASA / Gly-X-Gly max  (ARG 274, LYS 236) -- size-normalised,
                   which matters because Arg is the larger residue
  * n_sasa         charged-nitrogen SASA  (Arg: NE+NH1+NH2 ; Lys: NZ)
  * n_sasa_per_N   the same divided by the number of those N (3 vs 1) -- removes the
                   atom-count bias that makes a raw Arg-vs-Lys tip comparison unfair

Then per protein we take the mean over its Arg and over its Lys, and ask how often
LYS > ARG across the set.

    python3 pdb_sasa_survey.py ~/ion_binding_results --n 400
    python3 pdb_sasa_survey.py ~/ion_binding_results --n 400 --skip-download   # reuse cache
"""
# ---------------------------------------------------------------------------------------------
# Repository note. The authors' survey script, with two fixes made in November 2026: residue keys now
# include PDB insertion codes (before, the 705 Arg/Lys with one were all scored incomplete), and atoms
# deposited with occupancy 0.0 no longer count as present. The structure set was selected from the
# RCSB search API in August 2026; it is recorded in data/pdb_survey/pdb_ids.txt, and the committed
# tables were made from it with:
#     uv run python analysis/derive/pdb_survey.py WORKDIR --ids data/pdb_survey/pdb_ids.txt
# (structures are downloaded to WORKDIR/pdb_survey/, tables written to WORKDIR/figures/). Without --ids
# the script queries RCSB live, and since the PDB grows, the set will differ slightly:
#     uv run python analysis/derive/pdb_survey.py WORKDIR --n 10000
# ---------------------------------------------------------------------------------------------

from __future__ import annotations
import argparse
import csv
import json
import sys
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

warnings.filterwarnings("ignore")
from Bio.PDB import PDBParser, PDBIO, Select  # noqa: E402

MAXASA = {"ARG": 274.0, "LYS": 236.0}  # Tien et al. 2013 theoretical
NATOMS = {"ARG": ("NE", "NH1", "NH2"), "LYS": ("NZ",)}
# full side chain required for a residue to count (occupancy >= 0.5 on each)
SIDECHAIN = {"ARG": {"CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}, "LYS": {"CB", "CG", "CD", "CE", "NZ"}}
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
FILES = "https://files.rcsb.org/download/{}.pdb.gz"
OURS = {"2CDS": "lysozyme", "5RSA": "ribonuclease", "2CGA": "chymotrypsinogen"}


def _resnum(bres):
    """Residue number as FreeSASA reports it, including any insertion code (e.g. '52A')."""
    return f"{bres.id[1]}{bres.id[2].strip()}"


def _occupied(atom):
    """Atom counts as modelled if its occupancy is >= 0.5; a missing occupancy counts as 1, but an
    explicit 0.0 (deposited as unobserved) does not."""
    occ = atom.get_occupancy()
    return (1.0 if occ is None else occ) >= 0.5


def fetch_ids(n: int):
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.resolution_combined",
                        "operator": "less_or_equal",
                        "value": 2.0,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.deposited_polymer_monomer_count",
                        "operator": "range",
                        "value": {"from": 80, "to": 400},
                    },
                },
            ],
        },
        "return_type": "polymer_entity",
        "request_options": {
            "group_by": {"aggregation_method": "sequence_identity", "similarity_cutoff": 30},
            "group_by_return_type": "representatives",
            "paginate": {"start": 0, "rows": n},
        },
    }
    ids, start, PAGE = set(), 0, 1000
    while start < n:
        q["request_options"]["paginate"] = {"start": start, "rows": min(PAGE, n - start)}
        req = urllib.request.Request(
            SEARCH, data=json.dumps(q).encode(), headers={"Content-Type": "application/json"}
        )
        with urllib.request.urlopen(req, timeout=180) as r:
            d = json.load(r)
        got = d.get("result_set", [])
        if not got:
            break
        # identifiers look like "102L_1" -> keep the 4-char entry id
        ids |= {x["identifier"].split("_")[0] for x in got}
        start += len(got)
        print(f"  search: {len(ids)} unique entries after {start} rows", flush=True)
    return sorted(ids)


def download(pid: str, dest: Path):
    f = dest / f"{pid}.pdb.gz"
    if f.is_file() and f.stat().st_size > 400:
        return pid
    try:
        with urllib.request.urlopen(FILES.format(pid), timeout=60) as r:
            data = r.read()
        if len(data) > 400:
            f.write_bytes(data)
            return pid
    except Exception:
        pass
    return None


class Keep(Select):
    """one chain, no waters/hetero, no hydrogens or deuteriums"""

    def __init__(self, chain):
        self.chain = chain

    def accept_chain(self, c):
        return c.id == self.chain

    def accept_residue(self, r):
        return r.id[0] == " "

    def accept_atom(self, a):
        el = (a.element or "").strip().upper()
        nm = a.get_id().strip().upper()
        return not (el in ("H", "D") or (el == "" and nm[:1] in ("H", "D")))


def best_chain(model):
    """the protein chain with the most standard residues"""
    best, n_best = None, 0
    for ch in model:
        n = sum(
            1
            for r in ch
            if r.id[0] == " "
            and r.get_resname()
            in ("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO " "SER THR TRP TYR VAL").split()
        )
        if n > n_best:
            best, n_best = ch.id, n
    return best, n_best


def analyse(pid: str, pdbdir: Path, tmpdir: Path):
    """-> list of per-residue dicts for this entry's representative chain."""
    import freesasa
    import gzip

    f = pdbdir / f"{pid}.pdb.gz"
    if not f.is_file():
        return []
    try:
        with gzip.open(f, "rt") as fh:
            model = next(PDBParser(QUIET=True).get_structure(pid, fh).get_models())
    except Exception:
        return []
    chain, nres = best_chain(model)
    if chain is None or nres < 80:
        return []
    tmp = tmpdir / f"{pid}_{chain}.pdb"
    try:
        io = PDBIO()
        io.set_structure(model)
        io.save(str(tmp), Keep(chain))
        st = freesasa.Structure(str(tmp))
        res = freesasa.calc(st)
    except Exception:
        return []
    finally:
        pass
    # which Arg/Lys have a COMPLETE, well-occupied side chain? A missing Lys NZ
    # would otherwise be scored as zero exposure -- and surface Lys are exactly the
    # residues most often disordered, so this bias is not random.
    complete, bfac = set(), {}
    for bres in model[chain]:  # NB: not `res` -- that is the freesasa result
        rn = bres.get_resname()
        if rn not in SIDECHAIN:
            continue
        key = (rn, _resnum(bres))
        have = {a.get_id().strip() for a in bres if _occupied(a)}
        if SIDECHAIN[rn] <= have:
            complete.add(key)
        bs = [a.get_bfactor() for a in bres if a.get_id().strip() in NATOMS[rn]]
        bfac[key] = float(np.mean(bs)) if bs else float("nan")

    agg = {}
    for i in range(st.nAtoms()):
        rn = st.residueName(i).strip()
        if rn not in MAXASA:
            continue
        key = (rn, st.residueNumber(i).strip())
        a = agg.setdefault(key, {"tot": 0.0, "n": 0.0})
        area = res.atomArea(i)
        a["tot"] += area
        if st.atomName(i).strip() in NATOMS[rn]:
            a["n"] += area
    out = []
    for (rn, rid), a in agg.items():
        out.append(
            dict(
                pdb=pid,
                chain=chain,
                nres=nres,
                residue=rn,
                resid=rid,
                complete=int((rn, rid) in complete),
                bfac_N=round(bfac.get((rn, rid), float("nan")), 1),
                sasa_residue=round(a["tot"], 2),
                rsa=round(a["tot"] / MAXASA[rn], 4),
                n_sasa=round(a["n"], 2),
                n_sasa_per_N=round(a["n"] / len(NATOMS[rn]), 2),
            )
        )
    try:
        tmp.unlink()
    except OSError:
        pass
    return out


def _sasa_from_pdb(path: Path, want_resnames):
    """freesasa per-residue totals and charged-N sums for one plain PDB."""
    import freesasa

    st = freesasa.Structure(str(path))
    res = freesasa.calc(st)
    agg = {}
    for i in range(st.nAtoms()):
        rn = st.residueName(i).strip()
        if rn not in want_resnames:
            continue
        key = (rn, st.residueNumber(i).strip())
        a = agg.setdefault(key, {"tot": 0.0, "n": 0.0})
        a["tot"] += res.atomArea(i)
        if st.atomName(i).strip() in NATOMS[rn]:
            a["n"] += res.atomArea(i)
    return agg


def repair_sasa(pid: str, pdbdir: Path, tmpdir: Path):
    """SASA with UNMODELLED side chains rebuilt by pdb2pqr (repair_heavy).

    Dropping incomplete residues biases the Arg/Lys comparison, because the
    unmodelled atoms are overwhelmingly distal Lys side chains. Rebuilding keeps
    them -- at the cost that those coordinates are MODELLED (idealised rotamer),
    not observed. Rows carry rebuilt=1 so the two treatments can be compared.
    """
    import gzip
    import subprocess

    f = pdbdir / f"{pid}.pdb.gz"
    if not f.is_file():
        return []
    try:
        with gzip.open(f, "rt") as fh:
            model = next(PDBParser(QUIET=True).get_structure(pid, fh).get_models())
    except Exception:
        return []
    chain, nres = best_chain(model)
    if chain is None or nres < 80:
        return []
    incomplete = set()
    for bres in model[chain]:
        rn = bres.get_resname()
        if rn not in SIDECHAIN:
            continue
        have = {a.get_id().strip() for a in bres if _occupied(a)}
        if not SIDECHAIN[rn] <= have:
            incomplete.add((rn, _resnum(bres)))

    plain = tmpdir / f"{pid}_{chain}_in.pdb"
    rep = tmpdir / f"{pid}_{chain}_rep.pdb"
    clean = tmpdir / f"{pid}_{chain}_repclean.pdb"
    try:
        io = PDBIO()
        io.set_structure(model)
        io.save(str(plain), Keep(chain))
        r = subprocess.run(
            [
                "pdb2pqr30",
                "--ff=AMBER",
                "--keep-chain",
                f"--pdb-output={rep}",
                str(plain),
                str(tmpdir / f"{pid}.pqr"),
            ],
            capture_output=True,
            text=True,
            timeout=300,
        )
        if r.returncode != 0 or not rep.is_file():
            return []
        st2 = next(PDBParser(QUIET=True).get_structure(pid, str(rep)).get_models())
        ch2 = st2[chain] if chain in st2 else next(iter(st2))
        io2 = PDBIO()
        io2.set_structure(st2)
        io2.save(str(clean), Keep(ch2.id))
        agg = _sasa_from_pdb(clean, MAXASA)
    except Exception:
        return []
    finally:
        for p in (plain, rep, clean, tmpdir / f"{pid}.pqr"):
            try:
                p.unlink()
            except OSError:
                pass
    out = []
    for (rn, rid), a in agg.items():
        out.append(
            dict(
                pdb=pid,
                chain=chain,
                nres=nres,
                residue=rn,
                resid=rid,
                complete=1,
                rebuilt=int((rn, rid) in incomplete),
                bfac_N=float("nan"),
                sasa_residue=round(a["tot"], 2),
                rsa=round(a["tot"] / MAXASA[rn], 4),
                n_sasa=round(a["n"], 2),
                n_sasa_per_N=round(a["n"] / len(NATOMS[rn]), 2),
            )
        )
    return out


def make_figure(prot, outdir: Path):
    """Where do our three proteins sit in the ARG-LYS exposure distribution?"""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        from plot_style import apply_pub_style, panel_tag, TEXTWIDTH_IN

        apply_pub_style()
    except Exception:
        TEXTWIDTH_IN = 6.3

        def panel_tag(ax, letter, t="", **k):
            ax.set_title(t, loc="left")

    MARK = {
        "2CDS": ("Lysozyme", "#1f77b4"),
        "5RSA": ("Ribonuclease", "#2ca02c"),
        "2CGA": ("Chymotrypsinogen", "#d62728"),
    }
    keys = (
        ("d_rsa", "relative SASA", "ARG $-$ LYS  (relative SASA)"),
        ("d_n_sasa_per_N", "charged-N SASA per N", r"ARG $-$ LYS  (N SASA per N / Å$^2$)"),
    )
    fig, axes = plt.subplots(1, 2, figsize=(TEXTWIDTH_IN * 1.15, 2.7))
    for ax, (key, short, xlab) in zip(axes, keys):
        d = np.array([p[key] for p in prot], float)
        ax.hist(d, bins=34, color="0.72", edgecolor="k", linewidth=0.3)
        ax.axvline(0, color="k", lw=1.0)
        ax.axvline(d.mean(), color="0.25", ls=":", lw=1.0)
        ymax = ax.get_ylim()[1]
        for pid, (name, col) in MARK.items():
            me = next((p for p in prot if p["pdb"] == pid), None)
            if not me:
                continue
            pct = 100.0 * float((d < me[key]).mean())
            ax.axvline(me[key], color=col, lw=1.4)
            ax.text(
                me[key],
                ymax * 0.98,
                f" {name.split()[0]} ({pct:.0f}%)",
                rotation=90,
                va="top",
                ha="left",
                fontsize=5,
                color=col,
            )
        ax.set_xlabel(xlab, fontsize=6)
        ax.set_ylabel("proteins", fontsize=6)
        ax.tick_params(labelsize=5.5)
        frac = 100.0 * float((d < 0).mean())
        panel_tag(
            ax,
            "ab"[keys.index((key, short, xlab))],
            f"{short}: LYS>ARG in {frac:.0f}% of {len(d)}",
            fontsize=6,
        )
    fig.suptitle(
        "Arg vs Lys exposure across non-redundant PDB structures " "(dotted = set mean)", fontsize=6.5
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(outdir / "19_pdb_sasa_survey.png", dpi=300)
    plt.close(fig)
    print("  wrote 19_pdb_sasa_survey.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tree", type=Path)
    ap.add_argument("--n", type=int, default=400, help="cluster representatives to sample")
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument(
        "--ids",
        type=Path,
        help="use the PDB IDs in this file (one per line) instead of a live RCSB "
        "query; data/pdb_survey/pdb_ids.txt reproduces the paper's structure set",
    )
    ap.add_argument(
        "--plot-only", action="store_true", help="re-plot from an existing pdb_survey_proteins.csv"
    )
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument(
        "--repair",
        action="store_true",
        help="rebuild unmodelled side chains with pdb2pqr instead of "
        "dropping them (slower; writes *_repaired.csv)",
    )
    ap.add_argument(
        "--repair-max", type=int, default=400, help="cap structures sent through repair (pdb2pqr is slow)"
    )
    ap.add_argument(
        "--repair-needed",
        action="store_true",
        help="repair mode: only run pdb2pqr on structures that HAVE an "
        "incomplete Arg/Lys, then merge with the already-complete ones "
        "-> a full-set repaired residue table (all qualifying pdbs)",
    )
    args = ap.parse_args()

    if args.plot_only:
        f = args.tree / "figures" / "pdb_survey_proteins.csv"
        prot = []
        for r in csv.DictReader(f.open()):
            prot.append({k: (float(v) if k not in ("pdb",) and v != "" else v) for k, v in r.items()})
        print(f"re-plotting from {len(prot)} proteins")
        make_figure(prot, args.tree / "figures")
        return

    try:
        import freesasa  # noqa: F401
    except ImportError:
        sys.exit("freesasa required:  pip install freesasa")

    pdbdir = args.tree / "pdb_survey"
    tmpdir = args.tree / "pdb_survey" / "_tmp"
    pdbdir.mkdir(parents=True, exist_ok=True)
    tmpdir.mkdir(exist_ok=True)
    outdir = args.tree / "figures"
    outdir.mkdir(exist_ok=True)

    if args.ids:
        ids = sorted(
            {line.strip().upper() for line in args.ids.read_text().split() if line.strip()} | set(OURS)
        )
    else:
        ids = sorted(set(fetch_ids(args.n)) | set(OURS))  # always include our three
    print(f"non-redundant representatives requested: {args.n} -> {len(ids)} entries")

    if not args.skip_download:
        with ThreadPoolExecutor(args.workers) as ex:
            got = [p for p in ex.map(lambda p: download(p, pdbdir), ids) if p]
        print(f"downloaded/cached: {len(got)}")
    ids = [p for p in ids if (pdbdir / f"{p}.pdb.gz").is_file()]

    if args.repair or args.repair_needed:
        if args.repair_needed:
            # which cached structures actually contain an incomplete Arg/Lys?
            sel = []
            for pid in ids:
                for r in analyse(pid, pdbdir, tmpdir):
                    if not r["complete"]:
                        sel.append(pid)
                        break
            print(
                f"repair-needed: {len(sel)} of {len(ids)} structures have an "
                f"incomplete Arg/Lys and will go through pdb2pqr"
            )
        else:
            sel = ids[: args.repair_max]
            print(
                f"repair mode: rebuilding side chains for {len(sel)} structures "
                f"(pdb2pqr; this is the slow path)"
            )
        rrows = []
        for k, pid in enumerate(sel, 1):
            rrows += repair_sasa(pid, pdbdir, tmpdir)
            if k % 25 == 0:
                print(f"  repaired {k}/{len(sel)}", flush=True)
        if not rrows:
            return
        if args.repair_needed:
            # observed (complete) residues from every OTHER structure, so the merged
            # table spans all qualifying pdbs -- incl. those that needed no repair
            repaired_pids = {r["pdb"] for r in rrows}
            allrows = list(rrows)
            for pid in ids:
                if pid in repaired_pids:
                    continue
                for r in analyse(pid, pdbdir, tmpdir):
                    if r["complete"]:
                        r["rebuilt"] = 0
                        allrows.append(r)
            fields = sorted({k for r in allrows for k in r})
            with (outdir / "pdb_survey_residues_repaired_full.csv").open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
                w.writeheader()
                w.writerows(allrows)
            nb = sum(r["rebuilt"] for r in allrows)
            print(
                f"  full merged table: {len(allrows)} residues from "
                f"{len({r['pdb'] for r in allrows})} pdbs, {nb} rebuilt "
                f"-> pdb_survey_residues_repaired_full.csv"
            )
        else:
            with (outdir / "pdb_survey_residues_repaired.csv").open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rrows[0]))
                w.writeheader()
                w.writerows(rrows)
            nb = sum(r["rebuilt"] for r in rrows)
            print(
                f"  {len(rrows)} residues, {nb} rebuilt "
                f"({100*nb/len(rrows):.1f}%) -> pdb_survey_residues_repaired.csv"
            )
        return

    rows = []
    for k, pid in enumerate(ids, 1):
        rows += analyse(pid, pdbdir, tmpdir)
        if k % 50 == 0:
            print(f"  analysed {k}/{len(ids)}")
    if not rows:
        sys.exit("no Arg/Lys residues measured")

    with (outdir / "pdb_survey_residues.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # ---- per-protein means, then the ARG-LYS contrast
    ntot = {"ARG": 0, "LYS": 0}
    ndrop = {"ARG": 0, "LYS": 0}
    for r in rows:
        ntot[r["residue"]] += 1
        if not r["complete"]:
            ndrop[r["residue"]] += 1
    print("\nside-chain completeness (occupancy >= 0.5 on every side-chain atom):")
    for rn in ("ARG", "LYS"):
        print(
            f"    {rn}: dropped {ndrop[rn]}/{ntot[rn]} "
            f"({100*ndrop[rn]/max(1,ntot[rn]):.1f}%) as incomplete"
        )
    kept = [r for r in rows if r["complete"]]

    per = {}
    for r in kept:
        per.setdefault(r["pdb"], {"ARG": [], "LYS": []})[r["residue"]].append(r)
    prot = []
    for pid, d in per.items():
        if len(d["ARG"]) < 3 or len(d["LYS"]) < 3:  # need a few of each to average
            continue
        rec = dict(pdb=pid, n_arg=len(d["ARG"]), n_lys=len(d["LYS"]))
        for key in ("rsa", "sasa_residue", "n_sasa_per_N"):
            rec[f"ARG_{key}"] = float(np.mean([x[key] for x in d["ARG"]]))
            rec[f"LYS_{key}"] = float(np.mean([x[key] for x in d["LYS"]]))
            rec[f"d_{key}"] = rec[f"ARG_{key}"] - rec[f"LYS_{key}"]
        prot.append(rec)
    with (outdir / "pdb_survey_proteins.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prot[0]))
        w.writeheader()
        w.writerows(prot)

    print(f"\nproteins with >=3 complete Arg and >=3 complete Lys: {len(prot)}")
    for key, lab in (("rsa", "relative SASA"), ("n_sasa_per_N", "charged-N SASA per N")):
        d = np.array([p[f"d_{key}"] for p in prot])
        print(
            f"\n{lab}:  ARG-LYS mean {d.mean():+.4f}   "
            f"LYS>ARG in {int((d < 0).sum())}/{len(d)} ({100*(d<0).mean():.0f}%)"
        )
        for pid, name in OURS.items():
            me = next((p for p in prot if p["pdb"] == pid), None)
            if me:
                pct = 100.0 * float((d < me[f"d_{key}"]).mean())
                print(f"    {name:<17}{pid}  ARG-LYS {me[f'd_{key}']:+.4f}" f"   percentile {pct:.0f}")
    print(f"\nwrote pdb_survey_residues.csv, pdb_survey_proteins.csv -> {outdir}/")


if __name__ == "__main__":
    main()
