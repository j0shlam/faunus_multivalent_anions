#!/usr/bin/env python3
"""SI figure: the coarse-grained models of the three proteins (needs PyMOL).

OPTIONAL: install with `uv sync --extra render`. The published image is committed in figures/si, and
make_figures.py skips this script when PyMOL is missing.

PyMOL ray-traced view of the bead models actually simulated (not the all-atom structures): one sphere
per residue bead of radius sigma/2 from the topology; Arg red, Lys blue, other grey. Top row: a fixed
principal-axes orientation; bottom row: the same models rotated 180 degrees about the vertical axis.
Orthographic camera, same scale in every panel.

Reads   simulations/structures/cg_models/{protein}_WT_ph{pH}.{xyz,topology.yaml}
Writes  figures/si/figS_model_structures.{pdf,png}
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # analysis/common.py
import re
import sys
import tempfile
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import matplotlib.lines as mlines
import matplotlib.image as mpimg
from common import apply_pub_style, remove_spines

apply_pub_style()
plt.rcParams.update({"axes.unicode_minus": True})
MM = 1 / 25.4
from common import STRUCTURES, FIG_SI

AST = STRUCTURES / "cg_models"
OUT = FIG_SI
TMP = Path(tempfile.mkdtemp(prefix="cgpymol_"))
ARGC, LYSC, OTHERC = "#d62728", "#0072B2", "#c8c8c8"
AA = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}
FS_AXIS, FS_TICK, FS_LEG, FS_LETTER, FS_HEAD = 10, 8.5, 8, 11, 10
COND = [
    ("lysozyme_WT_ph7", "2CDS", "Lysozyme, pH 7"),
    ("ribonuclease_WT_ph5", "5RSA", "RNase A, pH 5"),
    ("acgn_WT_ph5", "2CGA", r"$\alpha$-Cgn, pH 5"),
]
WIN = 1400  # square render, px
FOV_HALF_A = 30.0  # orthographic half-extent (Å) the frame spans (shared scale)

atomline = re.compile(r"name:\s*([A-Za-z0-9]+).*?(?:σ|sigma):\s*([0-9.]+)", re.UNICODE)


def parse_topology(stem):
    sig = {}
    for ln in (AST / f"{stem}.topology.yaml").read_text().splitlines():
        s = ln.strip()
        if s.startswith("- {"):
            m = atomline.search(s)
            if m:
                sig[m.group(1)] = float(m.group(2))
    return sig


def parse_xyz(stem):
    names, xyz = [], []
    for ln in (AST / f"{stem}.xyz").read_text().splitlines()[2:]:
        p = ln.split()
        if len(p) >= 4:
            names.append(p[0])
            xyz.append([float(x) for x in p[1:4]])
    return np.array(names), np.array(xyz)


virtre = re.compile(r"^[NO]\d+$")


def pca_transform(coords):
    """Return a function applying the residue-derived PCA (centre+rotate+sign) to any points."""
    c0 = coords.mean(0)
    w, v = np.linalg.eigh(np.cov((coords - c0).T))
    v = v[:, np.argsort(w)[::-1]]
    proj = (coords - c0) @ v
    signs = np.array([-1.0 if np.sum(proj[:, k] ** 3) < 0 else 1.0 for k in range(3)])
    return lambda X: ((X - c0) @ v) * signs


def write_pdb(path, names, proj, rad):
    with open(path, "w") as f:
        for i, (n, xyz, r) in enumerate(zip(names, proj, rad), start=1):
            f.write(
                f"ATOM  {i%99999:5d}  CA  {n:>3s} A{i%9999:4d}    "
                f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00{r:6.2f}           C\n"
            )
        f.write("END\n")


DATA = {}
for stem, pid, lab in COND:
    sig = parse_topology(stem)
    names, xyz = parse_xyz(stem)
    m = np.array([n in AA for n in names])
    mv = np.array([bool(virtre.match(n)) for n in names])
    rn, rx = names[m], xyz[m]
    apply = pca_transform(rx)  # residue-derived transform, applied to both
    res_proj = apply(rx)
    vrt_proj = apply(xyz[mv])
    allnames = list(rn) + ["VRT"] * int(mv.sum())  # virtual charge sites as resname VRT
    allproj = np.vstack([res_proj, vrt_proj]) if mv.sum() else res_proj
    allrad = [sig[n] / 2.0 for n in rn] + [sig[n] / 2.0 for n in names[mv]]
    pdb = TMP / f"{stem}.pdb"
    write_pdb(pdb, allnames, np.asarray(allproj), np.asarray(allrad))
    write_pdb(
        TMP / f"{stem}_back.pdb",
        allnames,
        np.asarray(allproj) * np.array([-1.0, 1.0, -1.0]),
        np.asarray(allrad),
    )
    DATA[stem] = dict(
        pid=pid,
        lab=lab,
        pdb=str(pdb),
        n_arg=int((rn == "ARG").sum()),
        n_lys=int((rn == "LYS").sum()),
        n_res=int(m.sum()),
        n_vrt=int(mv.sum()),
        sig_arg=sig["ARG"],
        sig_lys=sig["LYS"],
    )

# ---------- PyMOL rendering ----------
import pymol
from pymol import cmd

pymol.finish_launching(["pymol", "-qc"])


def hx(h):
    return [int(h[i : i + 2], 16) / 255 for i in (1, 3, 5)]


VRTC = "#3a3a3a"
cmd.set_color("argc", hx(ARGC))
cmd.set_color("lysc", hx(LYSC))
cmd.set_color("otherc", hx(OTHERC))
cmd.set_color("vrtc", hx(VRTC))
cmd.bg_color("white")
cmd.set("orthoscopic", 1)
cmd.set("ray_opaque_background", 0)
cmd.set("ambient", 0.42)
cmd.set("specular", 0.25)
cmd.set("shininess", 20)
cmd.set("ray_shadows", 0)
cmd.set("ambient_occlusion_mode", 1)
cmd.set("ambient_occlusion_scale", 18.0)
cmd.set("antialias", 2)
cmd.set("ray_trace_mode", 1)
cmd.set("ray_trace_gain", 0.15)
cmd.set("field_of_view", 20.0)
DCAM = FOV_HALF_A / np.tan(np.deg2rad(10.0))  # camera distance for the target half-extent
VIEW = (
    1.0,
    0.0,
    0.0,
    0.0,
    1.0,
    0.0,
    0.0,
    0.0,
    1.0,
    0.0,
    0.0,
    -DCAM,
    0.0,
    0.0,
    0.0,
    DCAM - FOV_HALF_A,
    DCAM + FOV_HALF_A,
    0.0,
)


def render(pdb, png):
    cmd.delete("all")
    cmd.load(pdb, "m")
    cmd.hide("everything")
    cmd.show("spheres", "m")
    cmd.alter("m", "vdw=b")
    cmd.rebuild()
    cmd.color("otherc", "m")
    cmd.color("vrtc", "m and resn VRT")
    cmd.color("argc", "m and resn ARG")
    cmd.color("lysc", "m and resn LYS")
    cmd.set_view(VIEW)
    cmd.ray(WIN, WIN)
    cmd.png(png, dpi=600)


# calibration: two spheres 20 Å apart under the SAME view -> px per Å
def calibrate():
    cmd.delete("all")
    cmd.pseudoatom("c", pos=[-10, 0, 0], vdw=0.6)
    cmd.pseudoatom("c", pos=[10, 0, 0], vdw=0.6)
    cmd.show("spheres", "c")
    cmd.color("argc", "c")
    cmd.set_view(VIEW)
    p = str(TMP / "calib.png")
    cmd.ray(WIN, WIN)
    cmd.png(p, dpi=600)
    im = mpimg.imread(p)
    ink = (im[..., :3].sum(2) < 2.7) if im.shape[-1] >= 3 else (im < 0.9)
    cols = np.where(ink.any(0))[0]
    # two blobs -> split at the largest gap
    gaps = np.diff(cols)
    k = np.argmax(gaps)
    x1 = cols[: k + 1].mean()
    x2 = cols[k + 1 :].mean()
    return abs(x2 - x1) / 20.0


PXA = calibrate()
print(f"calibration: {PXA:.3f} px/Å  (DCAM={DCAM:.1f})")
for stem, d in DATA.items():
    render(d["pdb"], str(TMP / f"{stem}.png"))
    render(str(TMP / f"{stem}_back.pdb"), str(TMP / f"{stem}_back.png"))
    print("rendered", stem)

# ---------- assembly (house-style frame) ----------
IMGS = {s: mpimg.imread(str(TMP / f"{s}.png")) for s, _, _ in COND}
IMGS.update({s + "_back": mpimg.imread(str(TMP / f"{s}_back.png")) for s, _, _ in COND})
BAR_A = 20.0
bar_px = BAR_A * PXA


def blend(hexcol, t):
    c = np.array(matplotlib.colors.to_rgb(hexcol))
    f = (1 - t) * 0.42
    return tuple(c + (1 - c) * f)


def panel(ax, s, letter, lab, scalebar=False):
    remove_spines(ax)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    im = IMGS[s]
    ax.imshow(im)
    ax.set_xlim(0, im.shape[1])
    ax.set_ylim(im.shape[0], 0)
    ax.text(0.02, 0.98, letter, transform=ax.transAxes, fontsize=FS_LETTER, fontweight="bold", va="top")
    ax.text(0.5, 1.0, lab, transform=ax.transAxes, fontsize=FS_HEAD, ha="center", va="bottom")
    if scalebar:
        y0 = im.shape[0] * 0.90
        x0 = im.shape[1] * 0.06
        ax.plot([x0, x0 + bar_px], [y0, y0], color="0.1", lw=2.4, solid_capstyle="butt")
        ax.text(
            x0 + bar_px / 2,
            y0 - im.shape[0] * 0.015,
            "20 Å",
            ha="center",
            va="bottom",
            fontsize=FS_LEG,
            color="0.1",
        )


def schematic(ax):
    remove_spines(ax)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_aspect("equal")
    ax.set_xlim(-6.5, 15.0)
    ax.set_ylim(-6.5, 6.5)
    ax.add_patch(Circle((0, 0), 3.28, facecolor=blend(ARGC, 0.85), edgecolor="0.25", lw=0.6, zorder=2))
    ax.plot([0, 5.0], [0, 1.8], color="0.45", lw=0.8, ls=":", zorder=1)
    ax.add_patch(Circle((5.0, 1.8), 1.0, facecolor="#ffffff", edgecolor="#b03060", lw=1.2, zorder=3))
    ax.text(5.0, 1.8, "+", ha="center", va="center", fontsize=8, color="#b03060", fontweight="bold", zorder=4)
    ax.text(0, -4.2, "residue interaction\nbead (size σ)", ha="center", va="top", fontsize=FS_LEG - 2)
    ax.text(
        6.8, 1.8, "charge on separate\nvirtual site (σ = 2 Å)", ha="left", va="center", fontsize=FS_LEG - 2
    )
    ax.text(
        0.0,
        1.0,
        "schematic",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=FS_LEG - 1,
        style="italic",
        color="0.4",
    )


def legend_handles():
    return [
        mlines.Line2D([], [], marker="o", lw=0, ms=8, mfc=ARGC, mec="0.25", mew=0.5, label="Arg"),
        mlines.Line2D([], [], marker="o", lw=0, ms=8, mfc=LYSC, mec="0.25", mew=0.5, label="Lys"),
        mlines.Line2D(
            [], [], marker="o", lw=0, ms=8, mfc=OTHERC, mec="white", mew=0.5, label="other residue"
        ),
        mlines.Line2D(
            [],
            [],
            marker="o",
            lw=0,
            ms=4.5,
            mfc=VRTC,
            mec="0.25",
            mew=0.4,
            label="virtual charge site (σ=2 Å)",
        ),
    ]


def build_frontback(stem_out):
    fig, ax = plt.subplots(2, 3, figsize=(183 * MM, 132 * MM))
    for i, (s, pid, lab) in enumerate(COND):
        panel(ax[0, i], s, "ABC"[i], lab, scalebar=(i == 0))
        panel(ax[1, i], s + "_back", "DEF"[i], "", scalebar=False)
    fig.subplots_adjust(left=0.035, right=0.995, top=0.955, bottom=0.075, wspace=0.02, hspace=0.02)
    for r, t in ((0, "front"), (1, "back (rotated 180°)")):
        bb = ax[r, 0].get_position()
        fig.text(
            0.012,
            0.5 * (bb.y0 + bb.y1),
            t,
            rotation=90,
            ha="center",
            va="center",
            fontsize=FS_LEG,
            color="0.3",
        )
    fig.legend(
        handles=legend_handles(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.005),
        ncol=4,
        frameon=False,
        fontsize=FS_LEG,
        columnspacing=1.6,
        handletextpad=0.4,
    )
    fig.savefig(OUT / f"{stem_out}.pdf")
    fig.savefig(OUT / f"{stem_out}.png", dpi=450)
    plt.close(fig)
    print("wrote", stem_out)


build_frontback("figS_model_structures")
print("done; px/A =", round(PXA, 3))
