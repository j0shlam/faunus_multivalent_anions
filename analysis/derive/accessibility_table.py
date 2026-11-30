#!/usr/bin/env python3
"""SI table: atomistic and coarse-grained accessibility of every Arg and Lys -> data/derived/accessibility_*.csv

Atomistic       from simulations/structures/{2CDS,5RSA,2CGA}_heavy.pdb with FreeSASA (Lee-Richards,
                1.4 A probe, default radii, isolated chain; the same settings as the PDB survey):
                whole-residue SASA, RSA = SASA / maximum (Tien et al. 2013: Arg 274, Lys 236 A^2),
                and the SASA of the charged group (Arg NE+NH1+NH2, Lys NZ).
Coarse-grained  from data/derived/residue_descriptors.csv: accessible area of the residue bead and of
                its side-chain charge site (anion probe, 2.0 A), the area used in Figure 7.
The two use different probes on different representations, so compare rankings, not absolute values.

Writes  data/derived/accessibility_residues.csv, accessibility_summary.csv (agreement per protein),
        accessibility_structure_checks.csv (the PDB and model residues match), and
        figures/si/table_accessibility.tex
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
from pathlib import Path
import pandas as pd
import freesasa
from Bio.PDB import PDBParser
from scipy.stats import spearmanr

from common import STRUCTURES, DERIVED, FIG_SI

PDBDIR = STRUCTURES
CG = DERIVED / "residue_descriptors.csv"
OUT = DERIVED
PROT = [
    ("lysozyme", "2CDS", 7, "Lysozyme"),
    ("ribonuclease", "5RSA", 5, "RNase A"),
    ("acgn", "2CGA", 5, r"$\alpha$-Chymotrypsinogen"),
]
MAXASA = {"ARG": 274.0, "LYS": 236.0}  # Tien et al. 2013, theoretical
CHARGED = {"ARG": ("NE", "NH1", "NH2"), "LYS": ("NZ",)}
AA = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

cg = pd.read_csv(CG)
rows, checks = [], []
for prot, pdb, ph, name in PROT:
    f = PDBDIR / f"{pdb}_heavy.pdb"
    st = PDBParser(QUIET=True).get_structure(pdb, str(f))
    chain = next(iter(st[0]))
    residues = [r for r in chain if r.id[0] == " "]
    s = freesasa.Structure(str(f))
    res = freesasa.calc(s, freesasa.Parameters({"algorithm": freesasa.LeeRichards, "probe-radius": 1.4}))
    atom_sasa = {}
    for i in range(s.nAtoms()):
        atom_sasa[(s.chainLabel(i), int(s.residueNumber(i).strip()), s.atomName(i).strip())] = res.atomArea(i)
    # sequence check against the coarse-grained bead sequence of the production model
    c = cg[(cg.protein == prot) & (cg.pH == ph) & (cg.z == -4)].drop_duplicates("label")
    cg_basic = {int(lab[1:]): lab[0] for lab in c.label}
    pdb_basic = {r.id[1]: AA[r.get_resname()] for r in residues if r.get_resname() in ("ARG", "LYS")}
    seq_ok = cg_basic == pdb_basic
    checks.append(
        dict(
            protein=prot,
            pdb=pdb,
            n_residues=len(residues),
            n_arg_lys=len(pdb_basic),
            basic_positions_match_cg=seq_ok,
        )
    )
    assert seq_ok, f"{prot}: Arg/Lys positions differ between {pdb}_heavy.pdb and the CG model"
    for r in residues:
        rn = r.get_resname()
        if rn not in ("ARG", "LYS"):
            continue
        num = r.id[1]
        ch = chain.id
        tot = sum(atom_sasa.get((ch, num, a.get_id()), 0.0) for a in r)
        grp = sum(atom_sasa.get((ch, num, a), 0.0) for a in CHARGED[rn])
        lab = AA[rn] + str(num)
        cr = c[c.label == lab].iloc[0]
        rows.append(
            dict(
                protein=prot,
                protein_name=name,
                pdb=pdb,
                residue=lab,
                resname=rn,
                atomistic_sasa_A2=tot,
                atomistic_rsa=tot / MAXASA[rn],
                atomistic_charged_group_sasa_A2=grp,
                cg_bead_area_A2=float(cr.area_bead),
                cg_charge_site_area_A2=float(cr.area_sidechain_site),
            )
        )
T = pd.DataFrame(rows)
T.to_csv(OUT / "accessibility_residues.csv", index=False)
pd.DataFrame(checks).to_csv(OUT / "accessibility_structure_checks.csv", index=False)

# within-protein agreement between the two representations, by rank
summ = []
for prot, pdb, ph, name in PROT:
    t = T[T.protein == prot]
    summ.append(
        dict(
            protein=prot,
            n=len(t),
            rho_charged_vs_site=spearmanr(
                t.atomistic_charged_group_sasa_A2, t.cg_charge_site_area_A2
            ).statistic,
            rho_rsa_vs_bead=spearmanr(t.atomistic_rsa, t.cg_bead_area_A2).statistic,
            arg_mean_rsa=t[t.resname == "ARG"].atomistic_rsa.mean(),
            lys_mean_rsa=t[t.resname == "LYS"].atomistic_rsa.mean(),
            arg_mean_site=t[t.resname == "ARG"].cg_charge_site_area_A2.mean(),
            lys_mean_site=t[t.resname == "LYS"].cg_charge_site_area_A2.mean(),
        )
    )
S = pd.DataFrame(summ)
S.to_csv(OUT / "accessibility_summary.csv", index=False)
pd.set_option("display.width", 220)
print(pd.DataFrame(checks).to_string(index=False))
print()
print(S.round(3).to_string(index=False))


# ---------------- LaTeX tables for the SI (from write_latex_table.py) ----------------
NAME = {
    "lysozyme": ("Lysozyme", "2CDS"),
    "ribonuclease": ("RNase A", "5RSA"),
    "acgn": (r"$\alpha$-Chymotrypsinogen", "2CGA"),
}
L = []
L.append(r"\begin{table}[p]")
L.append(r"\centering\footnotesize\renewcommand{\arraystretch}{0.97}\setlength{\tabcolsep}{5pt}")
L.append(
    r"\caption{Solvent accessibility of every arginine and lysine in the atomistic crystal structures and in the coarse-grained models used in the simulations. Atomistic values use a 1.4~\AA{} water probe and coarse-grained values the 2.0~\AA{} anion radius, so the two are not comparable in absolute terms (Table~\ref{tab:accessagree} compares them by rank); definitions are given in Section~S3. The coarse-grained charge-site area is the quantity plotted in Figure~7. RSA can exceed 1 for a terminal residue, as for K1 of RNase~A, because the theoretical maximum refers to a residue within a chain.}"
)
L.append(r"\label{tab:accessibility}")
L.append(r"\begin{tabular}{lrrrrr}")
L.append(r"\hline")
L.append(
    r" & \multicolumn{3}{c}{Atomistic, 1.4~\AA{} probe} & \multicolumn{2}{c}{Coarse-grained, 2.0~\AA{} probe}\\"
)
L.append(
    r"Residue & SASA (\AA$^2$) & RSA & Charged group (\AA$^2$) & Bead (\AA$^2$) & Charge site (\AA$^2$)\\"
)
L.append(r"\hline")
for prot in ("lysozyme", "ribonuclease", "acgn"):
    nm, pdb = NAME[prot]
    t = T[T.protein == prot].copy()
    t["num"] = t.residue.str[1:].astype(int)
    L.append(rf"\multicolumn{{6}}{{@{{}}l}}{{\textit{{{nm}, PDB {pdb}}}}}\\")
    for rn in ("ARG", "LYS"):
        for _, r in t[t.resname == rn].sort_values("num").iterrows():
            L.append(
                f"{r.residue} & {r.atomistic_sasa_A2:.1f} & {r.atomistic_rsa:.2f} & "
                f"{r.atomistic_charged_group_sasa_A2:.1f} & {r.cg_bead_area_A2:.1f} & "
                f"{r.cg_charge_site_area_A2:.1f}\\\\"
            )
    L.append(r"\hline")
L.append(r"\end{tabular}")
L.append(r"\end{table}")
L.append("")

# compact agreement / group-mean table
L.append(r"\begin{table}[H]")
L.append(r"\centering\small\renewcommand{\arraystretch}{1.15}")
L.append(
    r"\caption{Arginine and lysine accessibility by group, and agreement between the atomistic and coarse-grained descriptors within each protein. Means are over the residues of Table~\ref{tab:accessibility}. Site area is the mean coarse-grained charge-site area, in \AA$^2$. $\rho$ is the Spearman rank correlation, over all arginines and lysines of the protein, between (i) the atomistic RSA and the coarse-grained bead area and (ii) the atomistic charged-group area and the coarse-grained charge-site area.}"
)
L.append(r"\label{tab:accessagree}")
L.append(r"\begin{tabular}{lrrrrrr}")
L.append(r"\hline")
L.append(
    r" & \multicolumn{2}{c}{Mean RSA} & \multicolumn{2}{c}{Site area} & \multicolumn{2}{c}{Spearman $\rho$}\\"
)
L.append(r"Protein & Arg & Lys & Arg & Lys & (i) & (ii)\\")
L.append(r"\hline")
for prot in ("lysozyme", "ribonuclease", "acgn"):
    s = S[S.protein == prot].iloc[0]
    nm, _ = NAME[prot]
    L.append(
        f"{nm} & {s.arg_mean_rsa:.2f} & {s.lys_mean_rsa:.2f} & {s.arg_mean_site:.1f} & "
        f"{s.lys_mean_site:.1f} & {s.rho_rsa_vs_bead:+.2f} & {s.rho_charged_vs_site:+.2f}\\\\"
    )
L.append(r"\hline")
L.append(r"\end{tabular}")
L.append(r"\end{table}")
L.append("")
L.append(r"% ---- SI Methods paragraph, Section S3 (structural analysis), one physical line ----")
L.append(
    r"\paragraph{Residue accessibility of the simulated proteins.} Atomistic accessibilities in Table~\ref{tab:accessibility} are computed from the hydrogen-free crystal structures from which the coarse-grained models were built (PDB 2CDS, 5RSA and 2CGA; single chain, residues numbered contiguously from 1), using FreeSASA with the Lee--Richards algorithm, a 1.4~\AA{} probe and default atomic radii on the isolated chain, the settings of the structural survey. SASA is the whole-residue solvent-accessible surface area; RSA divides it by the theoretical maximum of the residue type, 274~\AA$^2$ for Arg and 236~\AA$^2$ for Lys, the maxima used for the structural survey (main Methods); the charged-group area is the SASA of NE, NH1 and NH2 for Arg and of NZ for Lys, so it covers three atoms for Arg and one for Lys and is not directly comparable between the two residue types. Coarse-grained accessibilities are computed on the production models by sampling a 960-point Fibonacci sphere around each site, of radius $\sigma_i/2+2.0$~\AA, the anion radius, and counting the points that lie outside every other inflated site; the bead area is that of the residue bead, and the charge-site area that of the residue's first positive charge site, its side chain, which is also where the local potential of Figure~7 is evaluated. These areas depend only on geometry and are identical at pH 5, 7 and 9. The Arg and Lys positions of each crystal structure coincide one to one with those of the corresponding coarse-grained model."
)
(FIG_SI / "table_accessibility.tex").write_text("\n".join(L) + "\n")
print("wrote accessibility_tables.tex,", len(T), "residue rows")
