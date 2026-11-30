"""Readers for the Faunus files the analysis uses, so every script parses them the same way.

read_topology(path)        topology.yaml   -> {atom name: {"charge": q, "sigma": sigma}}
read_xyz(path)             .xyz            -> site names, coordinates (n x 3, Angstrom)
preferential_interactions(path)  output.yaml -> the PreferentialInteraction results, in input order
                                                (anions first, then cations, in every run here)
read_dx(path)              OpenDX map      -> grid values, origin, voxel size
map_density(path)          input.yaml      -> the density a bulk-normalised map is divided by
"""

from pathlib import Path

import numpy as np
import yaml


class _Loader(yaml.SafeLoader):
    """SafeLoader that reads Faunus's custom tags (!Lambda, !Cuboid, !Every, ...) as plain values."""


def _untagged(loader, _suffix, node):
    if isinstance(node, yaml.MappingNode):
        return loader.construct_mapping(node)
    if isinstance(node, yaml.SequenceNode):
        return loader.construct_sequence(node)
    return loader.construct_scalar(node)


_Loader.add_multi_constructor("!", _untagged)


def load_yaml(path):
    return yaml.load(Path(path).read_text(), Loader=_Loader)


def read_topology(path):
    """Charge and diameter of every atom type. Protein sites use the key `σ`, ions `sigma`."""
    atoms = {}
    for a in load_yaml(path)["atoms"]:
        atoms[a["name"]] = {"charge": float(a["charge"]), "sigma": float(a.get("σ", a.get("sigma")))}
    return atoms


def read_xyz(path):
    """Site names and coordinates from an .xyz file (two header lines)."""
    rows = [line.split() for line in Path(path).read_text().splitlines()[2:]]
    rows = [r for r in rows if len(r) >= 4]
    names = [r[0] for r in rows]
    xyz = np.array([[float(v) for v in r[1:4]] for r in rows])
    return names, xyz


def preferential_interactions(path):
    out = load_yaml(path)
    return [a["preferential_interaction"] for a in out["analysis"] if "preferential_interaction" in a]


def read_dx(path):
    """OpenDX scalar grid as written by Faunus: values (x fastest), origin (centre of the first voxel)
    and voxel size h."""
    lines = Path(path).read_text().splitlines()
    shape = [int(x) for x in lines[1].split()[-3:]]
    origin = np.array([float(x) for x in lines[2].split()[1:4]])
    h = float(lines[3].split()[1])
    start = next(i for i, line in enumerate(lines) if "data follows" in line) + 1
    data = " ".join(
        line for line in lines[start:] if line and not line.startswith(("attribute", "object", "component"))
    )
    values = np.array(data.split(), float)
    n = shape[0] * shape[1] * shape[2]
    return values[:n].reshape(shape, order="F"), origin, h


def map_density(input_yaml, molecule="anions"):
    """The density (A^-3) that Faunus's SpatialDistribution divides by when `bulk_normalize: true`:
    the box-average number density of the selected ions, N / V_cell
    (faunus src/analysis/spatial_distribution/normalize.rs). Multiply a stored map by this, NOT by the
    PreferentialInteraction bulk concentration, to recover ion numbers; the two differ when ions bind."""
    inp = load_yaml(input_yaml)
    a, b, c = (float(v) for v in inp["system"]["cell"])
    n = next(int(m["N"]) for m in inp["system"]["blocks"] if m.get("molecule") == molecule)
    return n / (a * b * c)
