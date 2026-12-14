# %% 00  Build the Au models and the acetylene start geometries (Tier 1)
# Surfaces: Au(111) p(3x3) four layers, Au(211) (3,3,4), Au38 truncated octahedron.
# For each surface the clean model, plus C2H2 at a few sites in two orientations,
# plus C2H2 alone. Only starting geometries are made here; the relaxations are
# in 01_relax_models.py. Runs as one Jupyter cell or as `python scripts/00_build_sites.py`.
# Nothing here is a result. A0 is an assumed PBE lattice constant, to be checked
# with a Quantum ESPRESSO bulk calculation before any DFT comparison.

from pathlib import Path
import csv

import numpy as np
from ase.build import fcc111, fcc211, molecule
from ase.cluster import Octahedron
from ase.geometry import get_distances
from ase.io import write
from ase.neighborlist import neighbor_list

# ----------------------------- CONFIG ------------------------------------
A0 = 4.16            # Angstrom, assumed PBE lattice constant of Au [UNVERIFIED]
NN_CUT = 3.3         # Angstrom, between first (2.94) and second (4.16) neighbours
H_START = 2.6        # Angstrom, start height of the C2H2 centre above the site
MIN_AU_C = 2.1       # raise the molecule until the closest Au-C is at least this
VACUUM = 8.0         # Angstrom on each side of a slab before the molecule is added
NP_BOX = 22.0        # Angstrom, cubic box around the nanoparticle
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
OUTDIR = HERE / "results" / "00_structures_v2"   # v1 (Au211 as 54 atoms) is kept, superseded
# --------------------------------------------------------------------------


def neighbours(atoms):
    return neighbor_list("ijD", atoms, NN_CUT)


def coordination(atoms):
    i, _, _ = neighbours(atoms)
    return np.bincount(i, minlength=len(atoms))


def unit(v):
    return v / np.linalg.norm(v)


def outward_normals(atoms):
    """Unit vector pointing away from the neighbours of each atom."""
    i, _, D = neighbours(atoms)
    n = np.zeros((len(atoms), 3))
    np.add.at(n, i, -D)
    norm = np.linalg.norm(n, axis=1)
    out = np.zeros_like(n)
    ok = norm > 1e-6
    out[ok] = n[ok] / norm[ok][:, None]
    return out


def tangent(v, n):
    """Part of v perpendicular to n, normalised."""
    return unit(v - np.dot(v, n) * n)


def add_c2h2(base, pos, n, axis):
    """C2H2 with its centre at pos + h n and its axis along `axis` (perp. to n).
    The height is raised in 0.1 A steps until the closest Au-C is >= MIN_AU_C."""
    mol = molecule("C2H2")
    c = [a.index for a in mol if a.symbol == "C"]
    mol.translate(-mol.get_center_of_mass())
    mol.rotate(mol.positions[c[1]] - mol.positions[c[0]], axis)
    h = H_START
    while True:
        m = mol.copy()
        m.translate(pos + n * h)
        _, d = get_distances(m.positions[c], base.positions, cell=base.cell,
                             pbc=base.pbc)
        if d.min() >= MIN_AU_C or h > 6.0:
            break
        h += 0.1
    out = base + m
    out.cell, out.pbc = base.cell, base.pbc
    return out, h, float(d.min())


def exposed_slab(atoms):
    """Indices of atoms on the upper surface: CN < 12 and outward normal up."""
    cn, nrm = coordination(atoms), outward_normals(atoms)
    return [k for k in range(len(atoms)) if cn[k] < 12 and nrm[k, 2] > 0.3], cn, nrm


def pairs(atoms, idx):
    """Bonded pairs (a, b, D_ab) with both atoms in idx, each pair once."""
    i, j, D = neighbours(atoms)
    s = set(idx)
    seen, out = set(), []
    for a, b, d in zip(i, j, D):
        if a in s and b in s and a < b and (a, b) not in seen:
            seen.add((a, b))
            out.append((int(a), int(b), d))
    return out


def sites_slab111(atoms):
    idx, cn, nrm = exposed_slab(atoms)
    pos = atoms.positions
    sites = []
    a = idx[0]
    nbr = [p for p in pairs(atoms, idx) if a in p[:2]]
    t = tangent(nbr[0][2], nrm[a])
    sites.append(("top", pos[a], nrm[a], 1, [("para", t), ("perp", np.cross(nrm[a], t))]))
    a, b, d = pairs(atoms, idx)[0]
    n = unit(nrm[a] + nrm[b])
    t = tangent(d, n)
    sites.append(("bridge", pos[a] + d / 2, n, 2, [("para", t), ("perp", np.cross(n, t))]))
    # three fold hollows; hcp if an atom of the layer below sits under the centre
    i, j, D = neighbours(atoms)
    z_top = pos[idx, 2].max()
    below = [k for k in range(len(atoms)) if abs(pos[k, 2] - (z_top - A0 / np.sqrt(3))) < 0.3]
    found = {}
    for a, b, dab in pairs(atoms, idx):
        for c in idx:
            if c in (a, b):
                continue
            ca = [d for (x, y, d) in zip(i, j, D) if x == a and y == c]
            cb = [d for (x, y, d) in zip(i, j, D) if x == b and y == c]
            if not ca or not cb:
                continue
            dac = ca[0]
            centre = pos[a] + (dab + dac) / 3
            n = unit(nrm[a] + nrm[b] + nrm[c])
            v, _ = get_distances(centre[None, :], pos[below], cell=atoms.cell, pbc=atoms.pbc)
            lateral = np.linalg.norm(v[0] - np.outer(v[0] @ n, n), axis=1).min()
            kind = "hcp" if lateral < 0.4 else "fcc"
            if kind not in found:
                t = tangent(dab, n)
                found[kind] = (kind, centre, n, 3, [("para", t), ("perp", np.cross(n, t))])
        if len(found) == 2:
            break
    assert set(found) == {"fcc", "hcp"}, "did not find both hollow types on (111)"
    sites += [found["fcc"], found["hcp"]]
    return sites


def sites_slab211(atoms):
    idx, cn, nrm = exposed_slab(atoms)
    pos = atoms.positions
    by_cn = {}
    for k in idx:
        by_cn.setdefault(int(cn[k]), []).append(k)
    cn_edge, cn_terr = 7, 9
    assert cn_edge in by_cn and cn_terr in by_cn, f"unexpected CN set {sorted(by_cn)}"
    sites = []
    a = by_cn[cn_edge][0]
    nb = [p for p in pairs(atoms, by_cn[cn_edge]) if a in p[:2]]
    t = tangent(nb[0][2], nrm[a])                      # along the step edge
    sites.append(("edge_top", pos[a], nrm[a], 1, [("alongedge", t), ("acrossedge", np.cross(nrm[a], t))]))
    a = by_cn[cn_terr][0]
    nb = [p for p in pairs(atoms, idx) if a in p[:2]]
    t = tangent(nb[0][2], nrm[a])
    sites.append(("terrace_top", pos[a], nrm[a], 1, [("para", t), ("perp", np.cross(nrm[a], t))]))
    a, b, d = pairs(atoms, by_cn[cn_edge])[0]
    n = unit(nrm[a] + nrm[b])
    t = tangent(d, n)
    sites.append(("edge_bridge", pos[a] + d / 2, n, 2, [("alongedge", t), ("acrossedge", np.cross(n, t))]))
    mixed = [p for p in pairs(atoms, idx)
             if {int(cn[p[0]]), int(cn[p[1]])} == {cn_edge, cn_terr}]
    a, b, d = mixed[0]
    n = unit(nrm[a] + nrm[b])
    t = tangent(d, n)
    sites.append(("edge_terrace_bridge", pos[a] + d / 2, n, 2, [("para", t), ("perp", np.cross(n, t))]))
    return sites


def sites_np(atoms):
    cn, nrm = coordination(atoms), outward_normals(atoms)
    pos = atoms.positions
    surf = [k for k in range(len(atoms)) if cn[k] < 12]
    cn_vertex = int(cn[surf].min())
    cn_facet = int(np.max([cn[k] for k in surf]))
    vert = [k for k in surf if cn[k] == cn_vertex]
    facet = [k for k in surf if cn[k] == cn_facet]
    sites = []
    a = vert[0]
    nb = [p for p in pairs(atoms, surf) if a in p[:2]]
    t = tangent(nb[0][2], nrm[a])
    sites.append(("vertex_top", pos[a], nrm[a], 1, [("para", t), ("perp", np.cross(nrm[a], t))]))
    a = facet[0]
    nb = [p for p in pairs(atoms, surf) if a in p[:2]]
    t = tangent(nb[0][2], nrm[a])
    sites.append(("f111_top", pos[a], nrm[a], 1, [("para", t), ("perp", np.cross(nrm[a], t))]))
    a, b, d = pairs(atoms, vert)[0]
    n = unit(nrm[a] + nrm[b])
    t = tangent(d, n)
    sites.append(("edge_bridge", pos[a] + d / 2, n, 2, [("para", t), ("perp", np.cross(n, t))]))
    # (100) four fold hollow: four vertex atoms on a square (4 sides nn, 2 diagonals sqrt2 nn)
    nn = A0 / np.sqrt(2)
    sq = None
    for q in __import__("itertools").combinations(vert, 4):
        d = np.linalg.norm(pos[list(q)][:, None] - pos[list(q)][None], axis=2)
        d = np.sort(d[np.triu_indices(4, 1)])
        if np.allclose(d[:4], nn, atol=0.2) and np.allclose(d[4:], nn * np.sqrt(2), atol=0.3):
            sq = list(q)
            break
    if sq is not None:
        centre = pos[sq].mean(axis=0)
        n = unit(centre - pos.mean(axis=0))
        side = tangent(pos[sq[1]] - pos[sq[0]], n)
        diag = tangent(pos[sq[2]] - pos[sq[0]], n)
        # sort so that "side" is really a side and not a diagonal
        dd = [np.linalg.norm(pos[sq[k]] - pos[sq[0]]) for k in (1, 2, 3)]
        order = np.argsort(dd)
        side = tangent(pos[sq[1 + order[0]]] - pos[sq[0]], n)
        diag = tangent(pos[sq[1 + order[2]]] - pos[sq[0]], n)
        sites.append(("f100_hollow", centre, n, 4, [("side", side), ("diag", diag)]))
    else:
        print("WARNING: no (100) square of vertex atoms found; f100_hollow skipped")
    return sites


def fixed_mask(atoms, frac=0.5):
    """1 for atoms in the lower `frac` of the slab thickness (kept fixed in the relaxations)."""
    z = atoms.positions[:, 2]
    return (z < z.min() + frac * (z.max() - z.min())).astype(int)


# ---------------- clean surfaces ----------------
clean = {}
s111 = fcc111("Au", (3, 3, 4), a=A0, vacuum=VACUUM, orthogonal=False)
s111.pbc = True
s111.arrays["fixed"] = fixed_mask(s111)
clean["Au111"] = (s111, sites_slab111)

# (3,3,6) gave 54 atoms and 14.4 A thickness (first build, results/00_structures, superseded);
# (3,3,4) gives 36 atoms and 9.3 A, the same atom count as the (111) slab.
s211 = fcc211("Au", (3, 3, 4), a=A0, vacuum=VACUUM, orthogonal=True)
s211.pbc = True
s211.arrays["fixed"] = fixed_mask(s211)
clean["Au211"] = (s211, sites_slab211)

np38 = Octahedron("Au", length=4, cutoff=1, latticeconstant=A0)
assert len(np38) == 38, f"expected 38 atoms, got {len(np38)}"
np38.set_cell([NP_BOX] * 3)
np38.center()
np38.pbc = False
np38.arrays["fixed"] = np.zeros(len(np38), dtype=int)
clean["Au38"] = (np38, sites_np)

# ---------------- assemble ----------------
OUTDIR.mkdir(parents=True, exist_ok=True)
out_file = OUTDIR / "structures.extxyz"
if out_file.exists():
    raise SystemExit(f"{out_file} exists; keep it and choose a new OUTDIR to rebuild")

frames, rows = [], []


def keep(atoms, label, kind, surface, site, orient, start_contacts, extra=""):
    atoms.info.update(label=label, kind=kind, surface=surface, site=site,
                      orient=orient, start_contacts=int(start_contacts))
    if "fixed" not in atoms.arrays or len(atoms.arrays["fixed"]) != len(atoms):
        fx = np.zeros(len(atoms), dtype=int)
        old = atoms.info.pop("_fixed_base", None)
        if old is not None:
            fx[:len(old)] = old
        atoms.arrays["fixed"] = fx
    frames.append(atoms)
    rows.append(dict(label=label, kind=kind, surface=surface, site=site, orient=orient,
                     natoms=len(atoms), n_fixed=int(atoms.arrays["fixed"].sum()), note=extra))


gas = molecule("C2H2")
gas.center(vacuum=7.5)
gas.pbc = False
keep(gas, "C2H2_gas", "gas", "gas", "-", "-", 0)

for name, (slab, finder) in clean.items():
    cn = coordination(slab)
    print(f"{name}: {len(slab)} atoms, CN histogram {dict(zip(*np.unique(cn, return_counts=True)))}, "
          f"cell {np.round(slab.cell.lengths(), 2)}, fixed {int(slab.arrays['fixed'].sum())}")
    keep(slab.copy(), f"{name}_clean", "clean", name, "-", "-", 0)
    for site, pos, n, expect, orients in finder(slab):
        for oname, axis in orients:
            base = slab.copy()
            fx = base.arrays["fixed"].copy()
            ads, h, dmin = add_c2h2(base, pos, n, unit(axis))
            ads.info["_fixed_base"] = fx
            keep(ads, f"{name}_{site}_{oname}", "ads", name, site, oname, expect,
                 f"start height {h:.1f} A, min Au-C {dmin:.2f} A, normal {np.round(n, 2).tolist()}")
            print(f"   {name}_{site}_{oname}: {len(ads)} atoms, height {h:.1f} A, min Au-C {dmin:.2f} A, "
                  f"normal {np.round(n, 2).tolist()}")

for f in frames:
    f.info.pop("_fixed_base", None)
write(out_file, frames, format="extxyz")
with open(OUTDIR / "index.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
n_ads = sum(r["kind"] == "ads" for r in rows)
print(f"wrote {len(frames)} structures ({n_ads} adsorbed) to {out_file}")
