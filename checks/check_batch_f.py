# %% check_batch_f  Independent check of 23_compare_batch_f.py (PBE+D3 along the MH-1 NEB path)
# Different route from 23: ASE's espresso-out reader instead of regular expressions, and the PBE part of each image from
# [ASE energy] - [torch-dftd D3] instead of QE's printed dispersion line. Per finished output: (1) no error block, one converged SCF;
# (2) ASE energy equals the last '!' energy; (3) the geometry used equals the NEB image of 21_neb_mh1.py (up to a rigid z shift);
# (4) E_ads(PBE) and E_ads(PBE+D3) of each image recomputed this way equal the table within 2 meV; (5) the model columns of the table
# equal a fresh evaluation of MH-1 omat_pbe at images 3 and 6 (spot check). Missing outputs are skipped. Bookkeeping only.

from pathlib import Path
import csv
import os
import re

import numpy as np
import torch
from ase.io import read
from ase.units import create_units
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

U06 = create_units("2006")
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch7"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "14_batchF"))
A = HERE / "qe_outputs" / "batchA_fetch3"
D4 = HERE / "qe_outputs" / "r26y_fetch4"
C3 = HERE / "qe_outputs" / "r26y_fetch3"
JOB_OF = {1: "b19", 2: "b19", 3: "b19", 4: "b19", 5: "b20", 6: "b20", 7: "b20"}
passed = failed = 0
d3calc = TorchDFTD3Calculator(device="cpu", damping="bj", xc="pbe", dtype=torch.float64, abc=False)


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


def d3_local(at):
    b = at.copy()
    b.pbc = True
    b.calc = d3calc
    return b.get_potential_energy()


def ase_e(f):
    return read(f, format="espresso-out", index=-1).get_potential_energy()


imgs = read(HERE / "results" / "13_neb" / "neb_mh1_images.extxyz", index=":")
tab = list(csv.DictReader(open(OUT / "neb_path_profile.csv"))) if (OUT / "neb_path_profile.csv").exists() else []
done = {}
for k, job in JOB_OF.items():
    f = FETCH / job / f"f{k}" / "pw.out"
    if not f.exists() or "JOB DONE" not in f.read_text(errors="replace"):
        print(f"SKIP  image {k}: not finished or not fetched yet")
        continue
    t = f.read_text(errors="replace")
    check("Error in routine" not in t and t.count("convergence has been achieved") == 1, f"image {k}: finished, no error block, one converged SCF")
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    check(abs(ase_e(f) / U06["Ry"] - bang) < 1e-7, f"image {k}: ASE energy equals the last '!' energy ({bang:.8f} Ry)")
    used = read(f, format="espresso-out", index=0)
    d = used.positions - imgs[k].positions
    d = d - d[:, 2].mean() * np.array([0, 0, 1])
    check(used.get_chemical_symbols() == imgs[k].get_chemical_symbols() and np.abs(d).max() < 1e-3, f"image {k}: geometry used equals the NEB image up to a z shift (largest {np.abs(d).max():.1e} A)")
    done[k] = (f, read(f, format="espresso-out", index=-1))
if len(done) == 7 and tab:
    ref_pbe = ase_e(A / "relax_top/relax_clean/pw.out"), ase_e(A / "relax_bridge/relax_gas/pw.out")
    d3_clean = d3_local(read(A / "relax_top/relax_clean/pw.out", format="espresso-out", index=-1))
    d3_gas = d3_local(read(A / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1))
    for k, (f, at) in done.items():
        d3k = d3_local(at)
        e_pbe = (ase_e(f) - d3k) - ref_pbe[0] - ref_pbe[1]
        e_d3 = (ase_e(f) - d3k) + d3k - (ref_pbe[0] + d3_clean) - (ref_pbe[1] + d3_gas)
        check(abs(e_pbe - float(tab[k]["E_ads_PBE_eV"])) < 2e-3, f"image {k}: E_ads(PBE) {e_pbe:+.4f} eV recomputed equals the table")
        check(abs(e_d3 - float(tab[k]["E_ads_PBE_D3_eV"])) < 2e-3, f"image {k}: E_ads(PBE+D3) {e_d3:+.4f} eV recomputed equals the table")
    from mace.calculators import MACECalculator
    calc = MACECalculator(model_paths=str(Path.home() / ".cache/mace/mace-mh-1.model"), device="cpu", default_dtype="float64", head="omat_pbe")

    def et(a):
        b = a.copy()
        b.calc = calc
        return b.get_potential_energy()

    ec, eg = et(read(A / "relax_top/relax_clean/pw.out", format="espresso-out", index=-1)), et(read(A / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1))
    for k in (3, 6):
        e = et(imgs[k]) - ec - eg
        check(abs(e - float(tab[k]["E_ads_mh1_omat_pbe_eV"])) < 1e-3, f"image {k}: MH-1 omat_pbe E_ads {e:+.4f} eV re-evaluated equals the table")
print(f"\n{len(done)} of 7 images checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
