# %% check_batch_c  Independent check of the PBE relaxations from the models' bonded geometries (11_compare_batch_c.py)
# A different code path from 11: ASE's espresso-out reader instead of regular expressions. Per finished output:
# (1) no error block, energies equal converged SCFs; (2) ASE energy equals the last '!' energy; (3) the first image equals
# the model-relaxed start structure up to a rigid z shift; (4) the 18 fixed atoms did not move; (5) a converged BFGS run
# ends with every free force component below the threshold, a non-converged one is reported; (6) closest C-Au distance and
# Au-contact count recomputed from ASE's final geometry with ASE's minimum-image distances equal the table; (7) final E_ads
# recomputed from ASE energies equals the table. Missing outputs are skipped. Tests bookkeeping, not whether PBE is right.

from pathlib import Path
import csv
import os
import re

import numpy as np
from ase.io import read
from ase.units import create_units

U06 = create_units("2006")
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch3"))
REF = HERE / "qe_outputs" / "batchA_fetch3"
MANIFEST = HERE / "results" / "06_batchB" / "manifest_relax_b5b7.csv"
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "07_batchC"))      # OUT_DIR only for tests
RELAX = HERE / "results" / "01_relax"
FORC_THR_EV_A = 1.0e-3 * 13.605693123 / 0.529177210903
passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


def shift_equal(a, ref):
    d = a.positions - ref.positions
    return (a.get_chemical_symbols() == ref.get_chemical_symbols() and np.abs(d[:, :2]).max() < 1e-4
            and np.abs(d[:, 2] - d[:, 2].mean()).max() < 1e-4)


tab = {r["calc"]: r for r in csv.DictReader(open(OUT / "pbe_relaxed_from_model_geometries.csv"))} if (OUT / "pbe_relaxed_from_model_geometries.csv").exists() else {}
e_clean = read(REF / "relax_top/relax_clean/pw.out", format="espresso-out", index=-1).get_potential_energy()
e_gas = read(REF / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1).get_potential_energy()
done = 0
for r in csv.DictReader(open(MANIFEST)):
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    name = r["calc_dir"]
    if not f.exists() or "JOB DONE" not in f.read_text(errors="replace"):
        print(f"SKIP  {name}: not finished or not fetched yet")
        continue
    done += 1
    t = f.read_text(errors="replace")
    n_bang = len(re.findall(r"^!\s+total energy", t, re.M))
    n_conv = len(re.findall(r"convergence has been achieved", t))
    check("%%%%" not in t and n_bang == n_conv and n_bang >= 1, f"{name}: finished, no error block, {n_bang} energies and {n_conv} converged SCFs")
    traj = read(f, format="espresso-out", index=":")
    first, last = traj[0], traj[-1]
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    check(abs(last.get_potential_energy() / U06["Ry"] - bang) < 1e-7, f"{name}: ASE energy equals the last '!' energy ({bang:.8f} Ry)")
    start = [a for a in read(RELAX / r["model"] / "relaxed.extxyz", index=":") if a.info["label"] == r["label"]][0]
    check(shift_equal(first, start), f"{name}: first image equals the {r['model']} relaxed start structure up to a z shift")
    fixed = start.arrays["fixed"].astype(bool)
    move = np.abs(last.positions[fixed] - first.positions[fixed]).max()
    check(move < 1e-6, f"{name}: the {int(fixed.sum())} fixed atoms did not move (largest {move:.1e} A) over {len(traj)} images")
    free_force = np.abs(last.get_forces()[~fixed]).max()
    if "bfgs converged" in t:
        check(free_force <= FORC_THR_EV_A * 1.001, f"{name}: converged, largest free force component {free_force * 1000:.1f} meV/A (threshold {FORC_THR_EV_A * 1000:.1f})")
    else:
        print(f"NOTE  {name}: not a converged BFGS run; largest free force component {free_force * 1000:.1f} meV/A after {len(traj)} images")
    if name in tab:
        dist = last.get_all_distances(mic=True)
        sym = np.array(last.get_chemical_symbols())
        ci, ai = np.where(sym == "C")[0], np.where(sym == "Au")[0]
        d = dist[np.ix_(ci, ai)]
        check(abs(d.min() - float(tab[name]["closest_C_Au_A"])) < 2e-3, f"{name}: closest C-Au {d.min():.3f} A recomputed with ASE's minimum image equals the table")
        check(int((d < 2.8).any(axis=0).sum()) == int(tab[name]["n_au_within_2p8"]), f"{name}: Au atoms within 2.8 A of a C atom, {int((d < 2.8).any(axis=0).sum())}, equals the table")
        e_ads = last.get_potential_energy() - e_clean - e_gas
        check(abs(e_ads - float(tab[name]["E_ads_PBE_final_eV"])) < 1e-3, f"{name}: final E_ads(PBE) {e_ads:+.4f} eV recomputed from ASE energies equals the table")
print(f"\n{done} of 3 relaxations checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
