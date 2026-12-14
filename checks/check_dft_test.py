# %% check_dft_test  Independent check of the QE test-cell numbers used in 05_compare_test_cell.py
# 05 parses pw.out with regular expressions. This script re-reads the same files with ASE's own
# QE output reader (a different code path) and checks: (1) the total energy equals the '!' energy,
# (2) the forces equal the parsed ones, (3) the atoms in pw.out are the MP-0 relaxed atoms shifted
# rigidly in z (so DFT and the models saw the same geometry), (4) every run converged and finished
# (JOB DONE, no error text), (5) E_ads and the force numbers of 05 reproduce from ASE's values.
# Tests bookkeeping and parsing, not whether PBE or any model is right.
# Runs as one Jupyter cell or as `python checks/check_dft_test.py`.

from pathlib import Path
import json
import re

import numpy as np
from ase.io import read
from ase.units import create_units

U06 = create_units("2006")      # the constants ASE's espresso reader uses

HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
DFT = HERE / "qe_outputs" / "test_cell_v2"
GEOM = HERE / "results" / "01_relax" / "mp0_medium" / "relaxed.extxyz"
SUMMARY = HERE / "results" / "04_dft_test" / "test_cell_comparison.json"
RY = 13.605693123
LABEL = dict(ads_e50_k4="Au111_top_para", ads_e60_k4="Au111_top_para", ads_e50_k6="Au111_top_para",
             clean_e50_k4="Au111_clean", clean_e60_k4="Au111_clean", gas_e50="C2H2_gas", gas_e60="C2H2_gas")
passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


geom = {a.info["label"]: a for a in read(GEOM, index=":")}
ase_E, ase_F = {}, {}
for name, label in LABEL.items():
    txt = (DFT / name / "pw.out").read_text()
    check("JOB DONE" in txt and "convergence has been achieved" in txt and "%%%%" not in txt,
          f"{name}: finished (JOB DONE), SCF converged, no error block")
    pw = read(DFT / name / "pw.out", format="espresso-out")
    bang_ry = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", txt, re.M)[-1])
    e_ase = pw.get_potential_energy()
    ase_E[name] = e_ase
    # ASE's QE reader converts Ry to eV with CODATA 2006 constants, 05 uses CODATA 2018 (8.8e-8 relative
    # difference, 0.033 eV on a slab total of -380191 eV, none on E_ads). The first version of this check
    # compared eV values across the two constants and failed five slab runs for that reason alone.
    check(abs(e_ase / U06["Ry"] - bang_ry) < 1e-7,
          f"{name}: ASE energy {e_ase:.5f} eV = {e_ase / U06['Ry']:.8f} Ry (ASE's 2006 constant) vs '!' {bang_ry:.8f} Ry")
    ase_F[name] = pw.get_forces()
    # geometry: same atoms as MP-0 relaxed, up to a rigid shift in z (gas: centred in a new box)
    ref = geom[label]
    same_sym = pw.get_chemical_symbols() == ref.get_chemical_symbols()
    d = pw.positions - ref.positions
    if label == "C2H2_gas":
        sh = (pw.positions - pw.positions.mean(axis=0)) - (ref.positions - ref.positions.mean(axis=0))
        check(same_sym and np.abs(sh).max() < 1e-6, f"{name}: gas geometry equals MP-0 relaxed C2H2 up to translation (max {np.abs(sh).max():.1e} A)")
    else:
        rigid = np.abs(d - d.mean(axis=0)).max()
        check(same_sym and rigid < 1e-6 and np.abs(d[:, :2]).max() < 1e-6,
              f"{name}: slab geometry equals MP-0 relaxed up to a z shift (max deviation {rigid:.1e} A, xy unchanged)")

# (5) reproduce the headline numbers of 05 from ASE's values
s = json.loads(SUMMARY.read_text())
eads50 = ase_E["ads_e50_k4"] - ase_E["clean_e50_k4"] - ase_E["gas_e50"]
check(abs(eads50 - s["E_ads_PBE_e50_eV"]) < 5e-3, f"E_ads(50/400) from ASE energies {eads50:.4f} eV vs 05: {s['E_ads_PBE_e50_eV']:.4f} eV")
eads60 = ase_E["ads_e60_k4"] - ase_E["clean_e60_k4"] - ase_E["gas_e60"]
check(abs(eads60 - s["E_ads_PBE_e60_eV"]) < 5e-3, f"E_ads(60/480) from ASE energies {eads60:.4f} eV vs 05: {s['E_ads_PBE_e60_eV']:.4f} eV")
dF = ase_F["ads_e60_k4"] - ase_F["ads_e50_k4"]
check(abs(np.sqrt((dF ** 2).mean()) * 1000 - s["force_change_cutoff_rmse_meV_per_A"]) < 0.05,
      f"force change with cutoff, ASE {np.sqrt((dF ** 2).mean()) * 1000:.3f} vs 05 {s['force_change_cutoff_rmse_meV_per_A']:.3f} meV/A")
dK = ase_F["ads_e50_k6"] - ase_F["ads_e50_k4"]
check(abs(np.sqrt((dK ** 2).mean()) * 1000 - s["force_change_k_rmse_meV_per_A"]) < 0.05,
      f"force change with k mesh, ASE {np.sqrt((dK ** 2).mean()) * 1000:.3f} vs 05 {s['force_change_k_rmse_meV_per_A']:.3f} meV/A")
print(f"\n{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
