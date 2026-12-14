# %% check_batch_e  Independent check of the PBE+D3 relaxations (17_compare_batch_e.py)
# A different code path from 17: ASE's espresso-out reader for energies and geometries instead of regular expressions on the
# '!' lines. Per finished output: (1) no error block, converged BFGS, every SCF converged; (2) ASE energy (includes the
# dispersion term) of the last image equals the last '!' energy; (3) the first image equals the source geometry (PBE-relaxed
# structure the run started from, up to a rigid z shift); (4) the 18 fixed Au did not move over all images; (5) the largest free-atom
# force component of the last image, taken from ASE, is within the threshold and equals the table's value; (6) E_ads(PBE+D3,
# relaxed) recomputed from ASE energies equals the table; (7) the closest C-Au distance recomputed with ASE's minimum image
# equals the table; (8) the D3 contribution to the relaxation gain: gain in the table equals ASE last minus first energy
# (a sanity check that the energies of the table are the ones of the same run). Missing outputs are skipped.
# Tests bookkeeping, not whether PBE+D3 is right.

from pathlib import Path
import csv
import os
import re

import numpy as np
from ase.io import read
from ase.units import create_units

U06 = create_units("2006")
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch5"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "10_batchE"))
MANIFEST = HERE / "results" / "06_batchB" / "manifest_d3_relax_b11b15.csv"
passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


tab = {r["calc"]: r for r in csv.DictReader(open(OUT / "pbe_d3_relaxed.csv"))} if (OUT / "pbe_d3_relaxed.csv").exists() else {}
done = {}
for r in csv.DictReader(open(MANIFEST)):
    n, f = r["calc_dir"], FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists() or "JOB DONE" not in f.read_text(errors="replace"):
        print(f"SKIP  {n}: not finished or not fetched yet")
        continue
    t = f.read_text(errors="replace")
    nscf = len(re.findall(r"convergence has been achieved", t))
    nbang = len(re.findall(r"^!", t, re.M))
    check("Error in routine" not in t and ("bfgs converged" in t or "End of BFGS" in t) and nscf == nbang, f"{n}: finished, no error block, BFGS converged, {nbang} energies and {nscf} converged SCFs")
    imgs = read(f, format="espresso-out", index=":")
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    check(abs(imgs[-1].get_potential_energy() / U06["Ry"] - bang) < 1e-7, f"{n}: ASE energy of the last image equals the last '!' energy ({bang:.8f} Ry)")
    src = (HERE / r["source"])
    s0 = read(src, format="espresso-out", index=-1)
    d = imgs[0].positions - s0.positions
    d = d - d[:, 2:3].mean() * np.array([0, 0, 1])                    # remove a rigid z shift
    check(imgs[0].get_chemical_symbols() == s0.get_chemical_symbols() and np.abs(d).max() < 1e-3, f"{n}: first image equals the PBE source geometry up to a z shift (largest {np.abs(d).max():.1e} A)")
    if len(imgs[0]) > 4:
        au = [i for i, s in enumerate(imgs[0].get_chemical_symbols()) if s == "Au"]
        fixed = sorted(au, key=lambda i: imgs[0].positions[i, 2])[:18]
        mv = max(np.abs(im.positions[fixed] - imgs[0].positions[fixed]).max() for im in imgs)
        check(mv < 1e-4, f"{n}: the 18 fixed Au did not move over {len(imgs)} images (largest {mv:.1e} A)")
        free = [i for i in range(len(imgs[0])) if i not in fixed]
    else:
        free = list(range(4))
    fm = np.abs(imgs[-1].get_forces()[free]).max() * 1000
    check(fm <= 25.7 + 0.5, f"{n}: largest free-atom force component {fm:.1f} meV/A within the threshold (25.7)")
    if n in tab:
        check(abs(fm - float(tab[n]["fmax_free_meV_per_A"])) < 1.0, f"{n}: the table's fmax {tab[n]['fmax_free_meV_per_A']} equals the ASE value {fm:.1f}")
    done[n] = dict(first=imgs[0].get_potential_energy(), last=imgs[-1].get_potential_energy(), final=imgs[-1])

if "d3_gas" in done and "d3_clean" in done:
    for n, row in tab.items():
        if n not in done:
            continue
        e = done[n]["last"] - done["d3_clean"]["last"] - done["d3_gas"]["last"]
        check(abs(e - float(row["E_ads_PBE_D3_relaxed_eV"])) < 1e-3, f"{n}: E_ads(PBE+D3, relaxed) {e:+.4f} eV from ASE energies equals the table")
        check(abs((done[n]["last"] - done[n]["first"]) - float(row["relaxation_gain_eV"])) < 1e-3, f"{n}: relaxation gain {row['relaxation_gain_eV']} eV equals ASE last minus first energy {done[n]['last'] - done[n]['first']:+.4f} eV")
        at = done[n]["final"]
        c = [i for i, s in enumerate(at.get_chemical_symbols()) if s == "C"]
        au = [i for i, s in enumerate(at.get_chemical_symbols()) if s == "Au"]
        dm = min(at.get_distance(i, j, mic=True) for i in c for j in au)
        check(abs(dm - float(row["closest_C_Au_A"])) < 2e-3, f"{n}: closest C-Au {dm:.3f} A recomputed with ASE's minimum image equals the table")
print(f"\n{len(done)} of 6 calculations checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
