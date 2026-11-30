"""Anion density maps around the fixed protein, assigned to residues by power (radical) tessellation.

Faunus's SpatialDistribution stores g(x) = local anion number density / box-average anion density, in
1 A voxels in the protein frame (`sdf_anion.dx`, frame in `sdf_reference.xyz`). Ion numbers follow as
    N = rho_box * sum_voxels g dV,    rho_box = N_anion / V_cell   (faunus_io.map_density).

Every model site i (residue bead or auxiliary charge site) is a ball of radius R_i = sigma_i/2 + r_lig,
with r_lig the anion radius, so R_i is the protein-anion contact distance.
  * A voxel x belongs to the site minimising the power distance |x - c_i|^2 - R_i^2, and through it to
    a residue: a charge site belongs to the residue whose bead precedes it in the model file.
  * Its distance beyond contact is delta(x) = min_i (|x - c_i| - R_i); "within delta" means <= delta.

Usage (see analysis/derive/residue_populations_fig5.py):
    m = load_run(raw_dir, processed_dir, sim_dir)
    v = assign_voxels(m, keep_within=3.0)
    N_residue = v["g"][(v["residue"] == k) & (v["beyond"] <= 1.0)].sum() * v["dV"] * m["rho_box"]
"""

import numpy as np
from scipy.spatial import cKDTree

from faunus_io import map_density, preferential_interactions, read_dx, read_topology, read_xyz

AA3 = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
KNN = 24  # nearest sites searched per voxel; enough that the owning site is always among them


def residues(names):
    """[(bead index, residue number from 1, [indices of the residue's own charge sites])]."""
    beads = [i for i, n in enumerate(names) if n in AA3]
    out = []
    for k, i in enumerate(beads):
        end = beads[k + 1] if k + 1 < len(beads) else len(names)
        out.append((i, k + 1, [j for j in range(i + 1, end) if names[j] not in AA3]))
    return out


def residue_of_site(names):
    """Residue number (from 1) of every site; a charge site takes the number of the bead before it."""
    numbers, current = [], 0
    for n in names:
        if n in AA3:
            current += 1
        numbers.append(current)
    return np.array(numbers)


def load_run(raw_dir, processed_dir, sim_dir):
    """Everything needed to assign one run's anion map. Returns None if the run has no map."""
    dx = raw_dir / "sdf_anion.dx"
    if not dx.is_file():
        return None
    g, origin, h = read_dx(dx)
    anion = preferential_interactions(processed_dir / "output.yaml")[0]
    names, xyz = read_xyz(processed_dir / "sdf_reference.xyz")
    sigma = {name: a["sigma"] for name, a in read_topology(sim_dir / "topology.yaml").items()}
    r_lig = float(anion["ligand_radius/Å"])
    return dict(
        g=g,
        origin=origin,
        h=h,
        names=names,
        xyz=xyz,
        contact=np.array([sigma[n] / 2 + r_lig for n in names]),
        r_lig=r_lig,
        c_bulk=float(anion["concentration/Å⁻³"]["mean"]),  # true bulk, outside the 30 A domain
        rho_box=map_density(sim_dir / "input.yaml"),
    )  # what the map is normalised by


def assign_voxels(m, keep_within, edge_delta=None):
    """Assign every voxel within `keep_within` A beyond contact to a residue.

    Returns g (map values), beyond (delta of each voxel), residue (owning residue number) for the kept
    voxels, the voxel volume dV, and, if edge_delta is given, how many voxels within edge_delta of the
    protein lie on the faces of the map (nonzero would mean the map is too small to hold that domain)."""
    g, origin, h, xyz, contact = m["g"], m["origin"], m["h"], m["xyz"], m["contact"]
    axes = [origin[j] + h * np.arange(g.shape[j]) for j in range(3)]
    points = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
    values = g.ravel()
    dist, site = cKDTree(xyz).query(points, k=min(KNN, len(xyz)), workers=-1)
    beyond = (dist - contact[site]).min(1)
    clipped = None
    if edge_delta is not None:
        grid = beyond.reshape(g.shape)
        clipped = int(
            (grid[[0, -1]] <= edge_delta).sum()
            + (grid[:, [0, -1]] <= edge_delta).sum()
            + (grid[:, :, [0, -1]] <= edge_delta).sum()
        )
    keep = beyond <= keep_within
    dist, site, beyond, values = dist[keep], site[keep], beyond[keep], values[keep]
    owner = site[np.arange(len(site)), (dist**2 - contact[site] ** 2).argmin(1)]
    return dict(g=values, beyond=beyond, residue=residue_of_site(m["names"])[owner], dV=h**3, clipped=clipped)
