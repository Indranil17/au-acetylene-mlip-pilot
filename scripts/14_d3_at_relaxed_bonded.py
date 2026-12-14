# %% 14  What the three PBE-relaxed bonded structures look like, and D3 added to them from torch-dftd (NOT a QE run)
# Reads the final geometry of the three PBE relaxations of Batch C (qe_outputs/r26y_fetch3/{b5,b6,b7}) and
#   (a) describes each: closest C-Au, C-C, height of the C2H2 centre above the top Au layer, which top-layer Au atoms the two
#       C atoms sit over, and whether the three end in the same structure (RMS of the free Au + molecule positions after a rigid
#       in-plane shift is NOT attempted; the comparison is the sorted C-Au distance list and the energy);
#   (b) adds the D3(BJ, PBE, no three-body) energy at that geometry from torch-dftd. D3 in QE is a posteriori and depends on
#       the geometry only, so E(PBE+D3) = E(PBE) + E_D3(geometry). That torch-dftd reproduces QE's D3 term to 0.02 meV was
#       shown in 13_compare_batch_d.py on 11 other geometries; at these three geometries NO QE+D3 run exists, so the numbers
#       below are an ESTIMATE by a second route, to be confirmed by a QE run before being quoted as PBE+D3.
# Reference energies for E_ads(PBE+D3): clean slab and gas totals with D3 from the Batch D QE runs (qe_outputs/r26y_fetch4).
# Runs as `python scripts/14_d3_at_relaxed_bonded.py` with the environment that has ase + torch + torch-dftd. Writes results/08_batchD/d3_at_relaxed_bonded.csv.

from pathlib import Path
import csv
import re

import numpy as np
import torch
from ase.io import read
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
C3 = HERE / "qe_outputs" / "r26y_fetch3"
D4 = HERE / "qe_outputs" / "r26y_fetch4"
A = HERE / "qe_outputs" / "batchA_fetch3"
OUT = HERE / "results" / "08_batchD" / "d3_at_relaxed_bonded.csv"
CALCS = {"mp0_bridge": "b5", "mp0_hcp": "b6", "mpa0_bridge": "b7"}
RY = 13.605693123


def d3(a):
    a = a.copy()
    a.pbc = True
    a.calc = TorchDFTD3Calculator(device="cpu", damping="bj", xc="pbe", dtype=torch.float64, abc=False)
    return a.get_potential_energy()


def last_bang(p):
    return float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", p.read_text(errors="replace"), re.M)[-1]) * RY


def qe_d3_total(p):                      # QE's printed D3 term of a Batch D run, eV
    return float(re.findall(r"DFT-D3 Dispersion\s+=\s+(-?\d+\.\d+)\s+Ry", p.read_text(errors="replace"))[-1]) * RY


gas, clean = D4 / "b8/gas/pw.out", D4 / "b8/clean/pw.out"
e_gas_pbe, e_clean_pbe = last_bang(gas) - qe_d3_total(gas), last_bang(clean) - qe_d3_total(clean)
d3_gas, d3_clean = qe_d3_total(gas), qe_d3_total(clean)

rows, finals = [], {}
for name, job in CALCS.items():
    f = C3 / job / name / "pw.out"
    at = read(f, format="espresso-out", index=-1)
    finals[name] = at
    e_pbe_tot = last_bang(f)                                    # PBE total energy, no D3 (relaxation had none)
    e_pbe_ads = e_pbe_tot - e_clean_pbe - e_gas_pbe
    d3_tot = d3(at)
    dd3 = d3_tot - d3_clean - d3_gas
    sym = np.array(at.get_chemical_symbols())
    c_idx, au_idx = np.where(sym == "C")[0], np.where(sym == "Au")[0]
    ztop = np.sort(at.positions[au_idx, 2])[-9:].mean()            # mean z of the 9 top-layer Au
    top = au_idx[np.argsort(at.positions[au_idx, 2])[-9:]]
    cc = at.get_distance(c_idx[0], c_idx[1], mic=True)
    contacts = sorted(round(at.get_distance(c, a, mic=True), 3) for c in c_idx for a in au_idx if at.get_distance(c, a, mic=True) < 2.8)
    over = sorted({int(a) for c in c_idx for a in top if at.get_distance(c, a, mic=True) < 2.8})
    height = at.positions[c_idx, 2].mean() - ztop
    rows.append(dict(calc=name, E_ads_PBE_eV=round(e_pbe_ads, 4), dD3_torch_eV=round(dd3, 4), E_ads_PBE_plus_D3_estimate_eV=round(e_pbe_ads + dd3, 4),
                     CC_A=round(cc, 3), height_of_CC_midpoint_above_top_layer_A=round(height, 3), n_C_Au_below_2p8=len(contacts),
                     C_Au_distances_A=" ".join(map(str, contacts)), top_layer_Au_indices_in_contact=" ".join(map(str, over))))
    print(f"{name:<12s} E_ads PBE {e_pbe_ads:+.4f}  dD3 (torch-dftd) {dd3:+.4f}  PBE+D3 estimate {e_pbe_ads + dd3:+.4f} eV   C-C {cc:.3f}  height {height:.2f} A  "
          f"C-Au<2.8: {contacts}  top-layer Au in contact: {over}")

# same structure? positions of the molecule relative to the closest Au atom, and the energy
for a, b in (("mp0_bridge", "mpa0_bridge"), ("mp0_bridge", "mp0_hcp")):
    A1, B1 = finals[a], finals[b]
    ci = [i for i, s in enumerate(A1.get_chemical_symbols()) if s in "CH"]
    d = np.abs(A1.positions[ci] - B1.positions[ci]).max()
    print(f"largest coordinate difference of the four molecule atoms, {a} against {b}: {d:.3f} A (same cell and same in-plane origin, so a large number means a different site or orientation)")
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote", OUT)
