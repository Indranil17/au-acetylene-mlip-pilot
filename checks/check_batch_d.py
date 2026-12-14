# %% check_batch_d  Independent check of the PBE+D3 single points (13_compare_batch_d.py)
# A different code path from 13: ASE's espresso-out reader instead of regular expressions, and the D3 part obtained a different
# way. Per finished output: (1) no error block, one converged SCF; (2) ASE energy (which includes the dispersion term) equals
# the last '!' energy; (3) the geometry the calculation used equals the source geometry (Batch A final geometry from the
# fetched PBE relaxation, or the Batch B input); (4) E_ads(PBE+D3) recomputed from ASE energies equals the table; (5) the D3
# contribution to E_ads obtained as [E_ads from the new totals] - [E_ads from the EARLIER PBE runs read with ASE] equals the
# table's dD3 (this tests the 'Dispersion Correction' regex of 13 by a route that does not use it).
# Missing outputs are skipped. Tests bookkeeping, not whether PBE+D3 is right.

from pathlib import Path
import csv
import os
import re

import numpy as np
from ase.io import read
from ase.units import create_units

U06 = create_units("2006")
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch4"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "08_batchD"))        # OUT_DIR only for tests
MANIFEST = HERE / "results" / "06_batchB" / "manifest_d3_b8b10.csv"
A = HERE / "qe_outputs" / "batchA_fetch3"
B = HERE / "qe_outputs" / "r26y_fetch2"
OLD = {"gas": A / "relax_bridge/relax_gas/pw.out", "clean": A / "relax_top/relax_clean/pw.out",
       "a_top": A / "relax_top/relax_top/pw.out", "a_bridge": A / "relax_bridge/relax_bridge/pw.out",
       "a_hcp": A / "relax_hcp/relax_hcp/pw.out",
       **{f"{m}_{s}": B / j / f"{m}_{s}" / "pw.out" for m, j in (("mp0", "b3"), ("mpa0", "b4")) for s in ("top", "bridge", "hcp")}}
SOURCE_IN = {f"{m}_{s}": HERE / "qe_inputs/r26y_b3b4" / j / f"{m}_{s}" / "pw.in" for m, j in (("mp0", "b3"), ("mpa0", "b4")) for s in ("top", "bridge", "hcp")}
passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


def ase_e(f):
    return read(f, format="espresso-out", index=-1).get_potential_energy()


tab = {r["calc"]: r for r in csv.DictReader(open(OUT / "pbe_d3_adsorption.csv"))} if (OUT / "pbe_d3_adsorption.csv").exists() else {}
done = {}
for r in csv.DictReader(open(MANIFEST)):
    n, f = r["calc_dir"], FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists() or "JOB DONE" not in f.read_text(errors="replace"):
        print(f"SKIP  {n}: not finished or not fetched yet")
        continue
    t = f.read_text(errors="replace")
    check("Error in routine" not in t and t.count("convergence has been achieved") == 1, f"{n}: finished, no error block, one converged SCF")
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    check(abs(ase_e(f) / U06["Ry"] - bang) < 1e-7, f"{n}: ASE energy equals the last '!' energy ({bang:.8f} Ry)")
    used = read(f, format="espresso-out", index=0)
    if n in SOURCE_IN:
        ref = read(SOURCE_IN[n], format="espresso-in")
    else:
        ref = read(OLD[n], format="espresso-out", index=-1)
    d = used.positions - ref.positions
    check(used.get_chemical_symbols() == ref.get_chemical_symbols() and np.abs(d).max() < 1e-4, f"{n}: geometry used equals the source geometry (largest difference {np.abs(d).max():.1e} A)")
    done[n] = ase_e(f)

if "gas" in done and "clean" in done:
    for n, row in tab.items():
        if n not in done:
            continue
        e_new = done[n] - done["clean"] - done["gas"]
        check(abs(e_new - float(row["E_ads_PBE_D3_eV"])) < 1e-3, f"{n}: E_ads(PBE+D3) {e_new:+.4f} eV recomputed from ASE energies equals the table")
        e_old = ase_e(OLD[n]) - ase_e(OLD["clean"]) - ase_e(OLD["gas"])
        check(abs((e_new - e_old) - float(row["dD3_QE_eV"])) < 2e-3, f"{n}: dD3 {e_new - e_old:+.4f} eV from new-minus-earlier totals equals the table's {float(row['dD3_QE_eV']):+.4f} eV")
print(f"\n{len(done)} of 11 calculations checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
