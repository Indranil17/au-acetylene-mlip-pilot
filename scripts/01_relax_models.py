# %% 01  Relax every structure with each MACE foundation model (Tier 1, laptop CPU)
# Reads results/00_structures_v2/structures.extxyz. For each model: the bulk Au
# lattice constant, then every structure relaxed (BFGS, fmax below), with the
# bottom half of each slab fixed. Writes one row per structure to energies.csv
# after each relaxation, so a stop loses nothing. A model whose folder already
# exists is kept and skipped (a started run is never touched).
# CALC = "toy" runs the whole chain with a zero calculator as a plumbing test;
# its numbers are meaningless and go to a separate folder.
# Runs as one Jupyter cell or as `python scripts/01_relax_models.py`. No DFT here.

from pathlib import Path
import csv
import time

import numpy as np
from ase.build import bulk
from ase.calculators.calculator import Calculator, all_changes
from ase.constraints import FixAtoms
from ase.filters import FrechetCellFilter
from ase.geometry import get_distances
from ase.io import read, write
from ase.optimize import BFGS

# ----------------------------- CONFIG ------------------------------------
CALC = "mace"                    # "mace", or "toy" for the plumbing test
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CACHE = Path.home() / ".cache" / "mace"
MODELS = {                       # name: (weights file, head or None)
    "mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None),
    "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"),
    "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe"),
    "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
}
RUN = list(MODELS)               # which models to run, in this order
STRUCTURES = HERE / "results" / "00_structures_v2" / "structures.extxyz"
OUTDIR = HERE / "results" / ("01_relax" if CALC == "mace" else "01_relax_toy_smoke")
A0 = 4.16                        # Angstrom, start value for the bulk relaxation
FMAX = 0.02                      # eV/A, force criterion of the relaxations
MAX_STEPS = 600
DEVICE, DTYPE = "cpu", "float64"
CONTACT = 2.8                    # Angstrom, an Au is "in contact" with C2H2 below this
# --------------------------------------------------------------------------


class ZeroCalculator(Calculator):
    implemented_properties = ["energy", "free_energy", "forces", "stress"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        n = len(self.atoms)
        self.results = dict(energy=0.0, free_energy=0.0, forces=np.zeros((n, 3)),
                            stress=np.zeros(6))


def get_calc(name):
    if CALC == "toy":
        return ZeroCalculator()
    from mace.calculators import MACECalculator
    path, head = MODELS[name]
    kw = {"head": head} if head else {}
    return MACECalculator(model_paths=str(path), device=DEVICE, default_dtype=DTYPE, **kw)


def contacts(atoms):
    """(number of Au atoms within CONTACT of either C, closest C-Au, C-C distance)."""
    c = [a.index for a in atoms if a.symbol == "C"]
    au = [a.index for a in atoms if a.symbol == "Au"]
    if not c or not au:
        return 0, float("nan"), float("nan")
    _, d = get_distances(atoms.positions[c], atoms.positions[au], cell=atoms.cell, pbc=atoms.pbc)
    return int((d < CONTACT).any(axis=0).sum()), float(d.min()), float(atoms.get_distance(c[0], c[1], mic=True))


if not STRUCTURES.exists():
    raise SystemExit(f"{STRUCTURES} not found; run 00_build_sites.py first")
frames = read(STRUCTURES, index=":")
OUTDIR.mkdir(parents=True, exist_ok=True)
csv_path = OUTDIR / "energies.csv"
fields = ["model", "label", "kind", "surface", "site", "orient", "natoms", "E_eV", "converged",
          "steps", "fmax_final", "n_au_contact", "start_contacts", "min_C_Au", "CC_dist", "seconds"]
if not csv_path.exists():
    with open(csv_path, "w", newline="") as fh:
        csv.DictWriter(fh, fieldnames=fields).writeheader()
bulk_path = OUTDIR / "bulk.csv"
if not bulk_path.exists():
    bulk_path.write_text("model,a_A,E_per_atom_eV\n")

for name in RUN:
    folder = OUTDIR / name
    if folder.exists():
        print(f"kept, folder exists already: {folder}")
        continue
    folder.mkdir()
    t_model = time.time()
    calc = get_calc(name)
    # bulk Au lattice constant of this model
    b = bulk("Au", "fcc", a=A0, cubic=True)
    b.calc = calc
    BFGS(FrechetCellFilter(b), logfile=None).run(fmax=0.005, steps=300)
    a_model = float(b.cell.lengths()[0])
    with open(bulk_path, "a") as fh:
        fh.write(f"{name},{a_model:.4f},{b.get_potential_energy() / len(b):.6f}\n")
    print(f"[{name}] bulk Au a = {a_model:.3f} A")
    for m in frames:
        info = m.info
        atoms = m.copy()
        atoms.info.update(info)
        fixed = atoms.arrays["fixed"].astype(bool)
        if fixed.any():
            atoms.set_constraint(FixAtoms(mask=fixed))
        atoms.calc = calc
        t0 = time.time()
        opt = BFGS(atoms, logfile=None, maxstep=0.1)
        converged = bool(opt.run(fmax=FMAX, steps=MAX_STEPS))
        f = atoms.get_forces()
        n_c, d_min, d_cc = contacts(atoms) if info["kind"] == "ads" else (0, float("nan"), float("nan"))
        row = dict(model=name, label=info["label"], kind=info["kind"], surface=info["surface"],
                   site=info["site"], orient=info["orient"], natoms=len(atoms),
                   E_eV=f"{atoms.get_potential_energy():.6f}", converged=converged,
                   steps=opt.nsteps, fmax_final=f"{np.linalg.norm(f, axis=1).max():.4f}",
                   n_au_contact=n_c, start_contacts=info["start_contacts"],
                   min_C_Au=f"{d_min:.3f}", CC_dist=f"{d_cc:.3f}", seconds=f"{time.time() - t0:.1f}")
        with open(csv_path, "a", newline="") as fh:
            csv.DictWriter(fh, fieldnames=fields).writerow(row)
        atoms.set_constraint()
        atoms.calc = None
        write(folder / "relaxed.extxyz", atoms, format="extxyz", append=True)
        print(f"[{name}] {info['label']:<34s} E={row['E_eV']:>14s} eV  conv={converged!s:<5} "
              f"steps={opt.nsteps:<4d} contacts={n_c} (start {info['start_contacts']})  {row['seconds']} s",
              flush=True)
    print(f"[{name}] done in {(time.time() - t_model) / 60:.1f} min")
if CALC == "toy":
    print("toy calculator: numbers above are meaningless (smoke test only)")
