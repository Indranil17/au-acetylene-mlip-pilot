# %% 21  MH-1 (omat_pbe) nudged elastic band between the PBE-relaxed physisorbed and bonded C2H2 on Au(111) bridge; images for PBE single points
# Why: Batch A and C found two PBE minima for the bridge site, physisorbed (-0.028 eV, C-Au 3.86 A) and bonded (-0.198 eV, C-Au 2.09 A).
# Whether a model has the right landscape BETWEEN them (a barrier or none) is untested. This script finds the MH-1 omat_pbe path
# (9 images, the two ends are the PBE-relaxed structures, bottom 2 layers fixed, climbing image after a first relaxation) and writes
# the images for PBE+D3 single points (22_stage_batch_f.py). The energy of the path in MH-1 is a prediction of MH-1 only; the PBE energy
# along the same images (Batch F) is an upper bound for the PBE barrier along THIS path (a minimum-energy path in PBE could be lower).
# Also the energies of the other three models along the same images, for the landscape comparison.
# Rules for the later comparison are written in 23_compare_batch_f.py before its outputs exist.
# Runs as `python scripts/21_neb_mh1.py`. Writes results/13_neb/.

from pathlib import Path
import csv

import numpy as np
from ase.constraints import FixAtoms
from ase.io import read, write
from ase.mep import NEB
from ase.optimize import BFGS, FIRE

HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CACHE = Path.home() / ".cache" / "mace"
MODELS = {"mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"), "mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None),
          "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None), "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe")}
A = HERE / "qe_outputs" / "batchA_fetch3"
C3 = HERE / "qe_outputs" / "r26y_fetch3"
OUT = HERE / "results" / "13_neb"
N_INTERIOR, FMAX_PRE, FMAX, STEPS_PRE, STEPS = 7, 0.10, 0.05, 400, 600

from mace.calculators import MACECalculator

OUT.mkdir(parents=True, exist_ok=True)
phys = read(A / "relax_bridge/relax_bridge/pw.out", format="espresso-out", index=-1)
bond = read(C3 / "b5/mp0_bridge/pw.out", format="espresso-out", index=-1)
assert phys.get_chemical_symbols() == bond.get_chemical_symbols() and len(phys) == 40
# rigid z shift between the two files is removed through the fixed bottom layers (identical in both, both built from one template)
shift = (bond.positions[:36][np.argsort(bond.positions[:36, 2])[:18]] - phys.positions[:36][np.argsort(phys.positions[:36, 2])[:18]])
print(f"fixed bottom layers differ between the two ends by at most {np.abs(shift).max():.1e} A")
assert np.abs(shift).max() < 1e-3, "the two ends do not share their fixed layers"
# atom identity in the molecule: pick the C-C and H-H pairing with the smaller displacement
for pair in ((36, 37), (38, 39)):
    i, j = pair
    straight = np.linalg.norm(bond.positions[i] - phys.positions[i]) + np.linalg.norm(bond.positions[j] - phys.positions[j])
    swapped = np.linalg.norm(bond.positions[i] - phys.positions[j]) + np.linalg.norm(bond.positions[j] - phys.positions[i])
    if swapped < straight:
        p = bond.positions.copy()
        p[[i, j]] = p[[j, i]]
        bond.positions = p
        print(f"swapped atoms {i} and {j} of the bonded end ({swapped:.2f} against {straight:.2f} A total displacement)")
z = phys.positions[:, 2]
au = list(range(36))
fixed = sorted(au, key=lambda k: z[k])[:18]
images = [phys.copy()] + [phys.copy() for _ in range(N_INTERIOR)] + [bond.copy()]
neb = NEB(images, climb=False, method="improvedtangent", allow_shared_calculator=False)
neb.interpolate("idpp", mic=True)
mh_path, mh_head = MODELS["mh1_omat_pbe"]
for im in images:
    im.set_constraint(FixAtoms(indices=fixed))
    im.calc = MACECalculator(model_paths=str(mh_path), device="cpu", default_dtype="float64", head=mh_head)
print("relaxing the NEB with MH-1 omat_pbe (no climbing), then with the climbing image", flush=True)
BFGS(neb, logfile=None).run(fmax=FMAX_PRE, steps=STEPS_PRE)
neb.climb = True
conv = bool(BFGS(neb, logfile=None).run(fmax=FMAX, steps=STEPS))
e = np.array([im.get_potential_energy() for im in images])
fmax_img = [float(np.abs(im.get_forces()[[k for k in range(40) if k not in fixed]]).max()) for im in images]
print(f"NEB converged: {conv}; largest free force component per image: {[round(f, 3) for f in fmax_img]}")

# energies of all four models along the images (E_ads with each model's energies of the PBE-relaxed clean slab and gas)
clean = read(A / "relax_top/relax_clean/pw.out", format="espresso-out", index=-1)
gas = read(A / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1)
rows = []
profile = {}
for m, (p, h) in MODELS.items():
    calc = MACECalculator(model_paths=str(p), device="cpu", default_dtype="float64", **({"head": h} if h else {}))

    def et(at):
        b = at.copy()
        b.set_constraint()
        b.calc = calc
        return b.get_potential_energy()

    ec, eg = et(clean), et(gas)
    profile[m] = np.array([et(im) - ec - eg for im in images])
for k, im in enumerate(images):
    c = [x for x in range(40) if im[x].symbol == "C"]
    d = min(im.get_distance(ci, a, mic=True) for ci in c for a in au)
    rows.append(dict(image=k, closest_C_Au_A=round(d, 3), CC_A=round(im.get_distance(c[0], c[1], mic=True), 3), **{f"E_ads_{m}_eV": round(float(profile[m][k]), 4) for m in MODELS}))
with open(OUT / "neb_mh1_profile.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for im in images:
    im.set_constraint()
    im.calc = None
write(OUT / "neb_mh1_images.extxyz", images, format="extxyz")
mh = profile["mh1_omat_pbe"]
print("\nimage  C-Au (A)   E_ads in eV: " + "  ".join(f"{m[:12]:>12s}" for m in MODELS))
for k, r in enumerate(rows):
    print(f"{k:>3d}   {r['closest_C_Au_A']:6.2f}        " + "  ".join(f"{profile[m][k]:+12.3f}" for m in MODELS))
print(f"\nMH-1 path barrier from the physisorbed end: {mh.max() - mh[0]:+.3f} eV at image {int(mh.argmax())}; bonded end relative to physisorbed end {mh[-1] - mh[0]:+.3f} eV")
print(f"NEB converged = {conv}. wrote {OUT}")
