# %% check_batch_b  Independent check of 09_compare_batch_a-style numbers for the six single points
# A different code path from 09: ASE's espresso-out reader instead of regular expressions. Checks per finished output:
# (1) finished, no error block, one converged SCF; (2) ASE energy (back to Ry with ASE's own 2006 constant) equals the
# '!' line; (3) the geometry the calculation used (first image read back by ASE) equals the model-relaxed structure in
# results/01_relax up to a rigid z shift, and the slab/C2H2 order is intact; (4) ASE forces: the largest component
# equals what 09 reports; (5) E_ads(PBE at the model geometry) recomputed from ASE energies equals 09's table.
# Missing outputs are skipped and reported. Tests bookkeeping, not whether PBE or any model is right.

from pathlib import Path
import csv
import os
import re

import numpy as np
from ase.io import read
from ase.units import create_units

U06 = create_units("2006")
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch2"))
REF = HERE / "qe_outputs" / "batchA_fetch3"
MANIFEST_DIR = HERE / "results" / "06_batchB"
OUTDIR = Path(os.environ.get("OUT_DIR", MANIFEST_DIR))     # OUT_DIR only for tests
RELAX = HERE / "results" / "01_relax"
passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


def ase_e_ev(f):
    return read(f, format="espresso-out", index=-1).get_potential_energy()      # eV, ASE's own conversion


def shift_equal(a, ref):
    d = a.positions - ref.positions
    return (a.get_chemical_symbols() == ref.get_chemical_symbols() and np.abs(d[:, :2]).max() < 1e-4
            and np.abs(d[:, 2] - d[:, 2].mean()).max() < 1e-4)


table = {r["calc"]: r for r in csv.DictReader(open(OUTDIR / "pbe_at_model_minima.csv"))} if (OUTDIR / "pbe_at_model_minima.csv").exists() else {}
manifest = list(csv.DictReader(open(MANIFEST_DIR / "manifest.csv")))
clean_f, gas_f = REF / "relax_top/relax_clean/pw.out", REF / "relax_bridge/relax_gas/pw.out"
for f in (clean_f, gas_f):
    t = f.read_text(errors="replace")
    check("JOB DONE" in t and "Error in routine" not in t, f"{f.parent.name}: reference finished, no error block")
e_clean, e_gas = ase_e_ev(clean_f), ase_e_ev(gas_f)

done = 0
for r in manifest:
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    name = r["calc_dir"]
    if not f.exists() or "JOB DONE" not in f.read_text(errors="replace"):
        print(f"SKIP  {name}: not finished or not fetched yet")
        continue
    done += 1
    t = f.read_text(errors="replace")
    check("Error in routine" not in t and t.count("convergence has been achieved") == 1, f"{name}: finished, no error block, one converged SCF")
    ase = read(f, format="espresso-out", index=-1)
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    check(abs(ase.get_potential_energy() / U06["Ry"] - bang) < 1e-7, f"{name}: ASE energy equals the last '!' energy ({bang:.8f} Ry)")
    start = [a for a in read(RELAX / r["model"] / "relaxed.extxyz", index=":") if a.info["label"] == r["label"]][0]
    first = read(f, format="espresso-out", index=0)
    check(shift_equal(first, start), f"{name}: geometry used equals the {r['model']} relaxed structure up to a z shift ({len(first)} atoms)")
    if name in table:
        fmax_ase = float(np.abs(ase.get_forces()).max())
        check(abs(fmax_ase - float(table[name]["PBE_force_max_component_eV_A"])) < 2e-3, f"{name}: largest force component {fmax_ase:.3f} eV/A equals the table")
        e_ads = ase.get_potential_energy() - e_clean - e_gas
        check(abs(e_ads - float(table[name]["E_ads_PBE_at_model_geometry_eV"])) < 1e-3, f"{name}: E_ads(PBE) {e_ads:+.4f} eV recomputed from ASE energies equals the table")
print(f"\n{done} of {len(manifest)} single points checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
