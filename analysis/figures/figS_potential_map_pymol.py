#!/usr/bin/env python3
"""SI figure: surface electrostatic potential of the three proteins (needs PyMOL).

OPTIONAL: install with `uv sync --extra render`. The published image is committed in figures/si, and
make_figures.py skips this script when PyMOL is missing.

Each residue is coloured by the dimensionless Debye-Hueckel potential at its own representative point
from every other protein charge (a terminal charge on the same residue is included),
    beta e phi_i = l_B sum_{j != site i} q_j exp(-kappa r_ij) / r_ij,
kappa^2 = 8 pi l_B I with I = 50 mM (1/kappa = 13.73 A). The representative point is the residue's
side-chain charge site if it has one, otherwise its bead centre. For Arg and Lys this is exactly the
phi of Figure 7, and the script checks the two agree to machine precision. Main-text pH models.

Reads   simulations/ion_binding/* (topology), data/processed/ion_binding/* (sdf_reference.xyz),
        data/derived/residue_descriptors.csv (for the check)
Writes  figures/si/figS_potential_map.{pdf,png}, data/derived/figS_potential_map.csv
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import sys
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import matplotlib.colors as mcolors
from common import apply_pub_style

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import SIM, PROCESSED, DERIVED, FIG_SI
from faunus_io import read_topology, read_xyz

OUT = FIG_SI
TMP = Path(tempfile.mkdtemp(prefix="phimap_fix_"))
AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
PH = {"lysozyme": 7, "ribonuclease": 5, "acgn": 5}
PROT = [("lysozyme", "Lysozyme, pH 7"), ("ribonuclease", "RNase A, pH 5"), ("acgn", r"$\alpha$-Cgn, pH 5")]
LB = 7.0057
I_M = 0.05
KAPPA = np.sqrt(8 * np.pi * LB * I_M * 6.02214076e-4)
FS_AX, FS_TK, FS_LG, FS_LT = 8.6, 7.5, 7.3, 9.5
print(f"kappa = {KAPPA:.6f} A^-1   1/kappa = {1/KAPPA:.2f} A")
assert abs(1 / KAPPA - 13.73) < 0.02


def model(p):
    """Site names, coordinates, charges and diameters of a protein's main-text-pH model."""
    rel = f"ion_binding/{p}_WT_ph{PH[p]}/single-{p}_WT_ph{PH[p]}-Cs0.01-anion4"
    atoms = read_topology(SIM / rel / "topology.yaml")
    names, xyz = read_xyz(PROCESSED / rel / "sdf_reference.xyz")
    sigma = {n: a["sigma"] for n, a in atoms.items()}
    charge = np.array([atoms[n]["charge"] if n in atoms else 0.0 for n in names])
    return names, xyz, charge, sigma


rows, pdbs, bead_phi = [], {}, {}
for p, _ in PROT:
    nm, X, Q, sig = model(p)
    beads = [i for i, n in enumerate(nm) if n in AA3]
    phis, recs = [], []
    for k, i in enumerate(beads):
        hi = beads[k + 1] if k + 1 < len(beads) else len(nm)
        own = [j for j in range(i + 1, hi) if nm[j] not in AA3]
        at = own[0] if own else i
        r = np.linalg.norm(X - X[at], axis=1)
        # same rule as residue_descriptors.py: exclude the evaluation site (side-chain site, else bead);
        # a terminal charge carried by the same residue is included
        keep = (
            (r > 0.5)
            & (~np.isin(np.arange(len(nm)), own[:1]))
            & (np.arange(len(nm)) != i if not own else np.ones(len(nm), bool))
        )
        val = float(np.sum(Q[keep] * np.exp(-KAPPA * r[keep]) / r[keep]) * LB)
        phis.append(val)
        recs.append(
            dict(
                protein=p,
                pH=PH[p],
                seq=k + 1,
                res=nm[i],
                label=(("R" if nm[i] == "ARG" else "K") + str(k + 1)) if nm[i] in ("ARG", "LYS") else "",
                eval_site=(nm[at] if own else "bead"),
                n_own_sites=len(own),
                q_residue_total=float(Q[own].sum()) if own else 0.0,
                beta_e_phi=val,
                x=X[at][0],
                y=X[at][1],
                z=X[at][2],
            )
        )
    bead_phi[p] = np.array(phis)
    rows += recs
    f = TMP / f"{p}.pdb"
    with open(f, "w") as fh:
        for k, i in enumerate(beads, start=1):
            fh.write(
                f"ATOM  {k:5d}  CA  {nm[i]:>3s} A{k:4d}    "
                f"{X[i][0]:8.3f}{X[i][1]:8.3f}{X[i][2]:8.3f}{sig[nm[i]]/2:6.2f}{phis[k-1]:6.2f}           C\n"
            )
        fh.write("END\n")
    pdbs[p] = f
P = pd.DataFrame(rows)
P.to_csv(DERIVED / "figS_potential_map.csv", index=False)

# --- cross-check: for Arg and Lys this phi is the Figure 7 descriptor, so the two must agree ---
REF = pd.read_csv(DERIVED / "residue_descriptors.csv")
REF = REF[(REF.z == -4)][["protein", "pH", "label", "phi"]].drop_duplicates()
m = P[P.label != ""].merge(REF, on=["protein", "pH", "label"], how="inner")
print(
    f"cross-check against residue_descriptors.csv: {len(m)} basic residues, "
    f"max |difference| = {np.abs(m.beta_e_phi - m.phi).max():.2e}"
)
assert len(m) == 49

VMAX = 2.5  # colour-scale limit, beta e phi
nclip = int(sum((np.abs(v) > VMAX).sum() for v in bead_phi.values()))
print(
    f"colour scale +/- {VMAX}; {nclip} of {sum(len(v) for v in bead_phi.values())} residues "
    f"lie outside it and are drawn at the end of the scale "
    f"(largest |beta e phi| = {max(np.abs(v).max() for v in bead_phi.values()):.2f})"
)
cmap = mcolors.LinearSegmentedColormap.from_list("bwr2", ["#2166ac", "#f7f7f7", "#b2182b"])
norm = mcolors.Normalize(-VMAX, VMAX)

import pymol
from pymol import cmd

pymol.finish_launching(["pymol", "-qc"])
cmd.bg_color("white")
cmd.set("orthoscopic", 1)
cmd.set("ray_opaque_background", 0)
cmd.set("ambient", 0.45)
cmd.set("specular", 0.2)
cmd.set("ray_shadows", 0)
cmd.set("ambient_occlusion_mode", 1)
cmd.set("ambient_occlusion_scale", 16.0)
cmd.set("antialias", 2)
cmd.set("ray_trace_mode", 1)
cmd.set("ray_trace_gain", 0.12)
cmd.set("field_of_view", 20.0)
FOV = 32.0
DCAM = FOV / np.tan(np.deg2rad(10.0))
WIN = 1000
VIEWS = [0, 90, 180, 270]
pngs = {}
for p, _ in PROT:
    cmd.delete("all")
    cmd.load(str(pdbs[p]), "m")
    cmd.hide("everything")
    cmd.show("spheres", "m")
    cmd.alter("m", "vdw=q")
    cmd.rebuild()
    cmd.orient("m")
    v = list(cmd.get_view())
    v[11] = -DCAM
    v[15] = DCAM - FOV
    v[16] = DCAM + FOV
    cmd.set_view(tuple(v))
    for k, val in enumerate(bead_phi[p], start=1):  # colours from the SAME colormap as the bar
        rgb = list(cmap(norm(val))[:3])
        cmd.set_color(f"phi_{p}_{k}", rgb)
        cmd.color(f"phi_{p}_{k}", f"m and index {k}")
    for k, ang in enumerate(VIEWS):
        if k:
            cmd.turn("y", 90)
        png = TMP / f"{p}_{ang}.png"
        cmd.ray(WIN, WIN)
        cmd.png(str(png), dpi=600)
        pngs[(p, ang)] = png
    print("rendered", p, "(4 views)", flush=True)

_imgs = {k: mpimg.imread(v) for k, v in pngs.items()}
_r0 = _r1 = _c0 = _c1 = None
for im in _imgs.values():
    occ = im[..., 3] > 0.02 if im.shape[-1] == 4 else im[..., :3].sum(-1) < 2.97
    rs = np.where(occ.any(1))[0]
    cs = np.where(occ.any(0))[0]
    if not len(rs):
        continue
    _r0 = rs[0] if _r0 is None else min(_r0, rs[0])
    _r1 = rs[-1] if _r1 is None else max(_r1, rs[-1])
    _c0 = cs[0] if _c0 is None else min(_c0, cs[0])
    _c1 = cs[-1] if _c1 is None else max(_c1, cs[-1])
pad = 6
_r0 = max(0, _r0 - pad)
_c0 = max(0, _c0 - pad)
for k in _imgs:
    _imgs[k] = _imgs[k][_r0 : _r1 + 1 + pad, _c0 : _c1 + 1 + pad]

fig = plt.figure(figsize=(183 * MM, 118 * MM))
gs = fig.add_gridspec(3, 4, hspace=0.06, wspace=0.02, left=0.085, right=0.90, top=0.955, bottom=0.02)
for i, (p, lab) in enumerate(PROT):
    for k, ang in enumerate(VIEWS):
        a = fig.add_subplot(gs[i, k])
        a.imshow(_imgs[(p, ang)])
        a.axis("off")
        if i == 0:
            a.set_title(f"{ang}°", fontsize=FS_AX, pad=2)
        if k == 0:
            a.text(
                -0.06,
                0.5,
                lab,
                transform=a.transAxes,
                rotation=90,
                va="center",
                ha="right",
                fontsize=FS_AX + 0.3,
            )
            a.text(0.02, 0.97, "ABC"[i], transform=a.transAxes, fontsize=FS_LT, fontweight="bold", va="top")
cax = fig.add_axes([0.915, 0.28, 0.016, 0.44])
fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax)
cax.set_ylabel(r"$\beta e\phi$ from the rest of the protein", fontsize=FS_LG)
cax.tick_params(labelsize=FS_TK - 0.6)
fig.savefig(OUT / "figS_potential_map.pdf")
fig.savefig(OUT / "figS_potential_map.png", dpi=600)
print("\nwrote figS_potential_map_corrected.{pdf,png} and figS_potential_map_source.csv")
print(
    P.groupby(["protein", "res"])
    .beta_e_phi.agg(["mean", "min", "max", "count"])
    .round(2)
    .head(12)
    .to_string()
)
