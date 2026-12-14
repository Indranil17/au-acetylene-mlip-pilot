# %% check_batch_a  Independent check of the Batch A numbers produced by 07_compare_batch_a.py
# A different code path from 07: ASE's own QE reader instead of regular expressions, and the geometry that
# each calculation really used (read back from its pw.out) compared with the start structures in
# results/00_structures_v2. Checks: (1) every used output finished, converged, no error block;
# (2) energies from ASE (converted back to Ry with ASE's own constant) equal the '!' lines;
# (3) scan geometries: only z moved, molecule height equals the nominal height, slab equals the start slab;
# (4) relaxations: first image equals the start geometry, fixed atoms never moved, converged runs end with every
#     force component below the threshold; (5) E_int and E_ads reproduce from ASE's values.
# Missing outputs are skipped and reported. Tests bookkeeping, not whether PBE or any model is right.
# Runs as one Jupyter cell or as `python checks/check_batch_a.py`.

from pathlib import Path
import re

import numpy as np
import pandas as pd
from ase.io import read
from ase.units import create_units

U06 = create_units("2006")          # constants ASE's espresso reader uses
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH_DIRS = sorted((HERE / "qe_outputs").glob("batchA_fetch*"), reverse=True)
STARTS = {a.info["label"]: a for a in read(HERE / "results" / "00_structures_v2" / "structures.extxyz", index=":")}
OUT = HERE / "results" / "05_batchA"
SITES, HEIGHTS = ["top", "bridge", "hcp"], [2.2, 2.6, 3.0, 3.4, 4.0, 5.0]
FORC_THR_EV_A = 1.0e-3 * 13.605693123 / 0.529177210903   # the QE threshold in eV/A, per component
passed = failed = skipped = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


def get(rel):
    for d in FETCH_DIRS:
        f = d / rel / "pw.out"
        if f.exists() and "JOB DONE" in f.read_text(errors="replace"):
            return f
    return None


def shift_equal(a, ref):
    """a equals ref up to a rigid z shift (xy untouched)."""
    d = a.positions - ref.positions
    return a.get_chemical_symbols() == ref.get_chemical_symbols() and np.abs(d[:, :2]).max() < 1e-6 and np.abs(d[:, 2] - d[:, 2].mean()).max() < 1e-6


def bang_ry(f):
    return float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", f.read_text(), re.M)[-1])


def ase_ry(f):
    return read(f, format="espresso-out", index=-1).get_potential_energy() / U06["Ry"]


used = {}
names = [("scan_top/clean_unrelaxed_k6", "Au111_clean"), ("scan_top/gas_rigid", None)]
names += [(f"scan_{s}/{s}_h{h:.1f}", f"Au111_{s}_para") for s in SITES for h in HEIGHTS]
names += [("relax_top/relax_top", "Au111_top_para"), ("relax_bridge/relax_bridge", "Au111_bridge_para"),
          ("relax_hcp/relax_hcp", "Au111_hcp_para"), ("relax_top/relax_clean", "Au111_clean"), ("relax_bridge/relax_gas", None)]
for rel, _ in names:
    used[rel] = get(rel)
missing = [r for r, f in used.items() if f is None]
print(f"{len(used) - len(missing)} of {len(used)} outputs complete; not available yet: {missing if missing else 'none'}\n")

for rel, label in names:
    f = used[rel]
    if f is None:
        continue
    t = f.read_text(errors="replace")
    n_bang = len(re.findall(r"^!\s+total energy", t, re.M))
    n_conv = len(re.findall(r"convergence has been achieved", t))
    check("%%%%" not in t and n_bang == n_conv and n_bang >= 1, f"{rel}: finished, no error block, {n_bang} energies and {n_conv} converged SCFs")
    check(abs(ase_ry(f) - bang_ry(f)) < 1e-7, f"{rel}: ASE energy equals the last '!' energy ({bang_ry(f):.8f} Ry)")

# (3) scan geometry
for s in SITES:
    for h in HEIGHTS:
        rel = f"scan_{s}/{s}_h{h:.1f}"
        if used[rel] is None:
            continue
        a = read(used[rel], format="espresso-out", index=0)
        start = STARTS[f"Au111_{s}_para"]
        slab_ok = shift_equal(a[:36], start[:36])
        zt = a.positions[:36, 2].max()
        height = a[36:].get_center_of_mass()[2] - zt
        dxy = np.abs(a.positions[36:, :2] - start.positions[36:, :2]).max()
        check(slab_ok and abs(height - h) < 1e-3 and dxy < 1e-6 and a.get_chemical_symbols()[36:] == ["C", "C", "H", "H"],
              f"{rel}: slab as built, molecule at height {height:.3f} A (nominal {h}), xy of the molecule unchanged")
if used["scan_top/clean_unrelaxed_k6"]:
    a = read(used["scan_top/clean_unrelaxed_k6"], format="espresso-out", index=0)
    check(shift_equal(a, STARTS["Au111_clean"]), "scan_top/clean_unrelaxed_k6: equals the unrelaxed clean slab up to a z shift")

# (4) relaxations
for rel, label in names[-5:]:
    f = used[rel]
    if f is None:
        continue
    traj = read(f, format="espresso-out", index=":")
    first, last = traj[0], traj[-1]
    if label is not None:
        check(shift_equal(first, STARTS[label]), f"{rel}: first image equals the start structure up to a z shift")
        fixed = STARTS[label].arrays["fixed"].astype(bool)
        move = np.abs(last.positions[fixed] - first.positions[fixed]).max()
        check(move < 1e-6, f"{rel}: the {int(fixed.sum())} fixed atoms did not move (largest {move:.1e} A) over {len(traj)} images")
        free_force = np.abs(last.get_forces()[~fixed]).max()
        txt = f.read_text()
        if "bfgs converged" in txt:
            check(free_force <= FORC_THR_EV_A * 1.001, f"{rel}: converged, largest free force component {free_force * 1000:.1f} meV/A (threshold {FORC_THR_EV_A * 1000:.1f})")
        else:
            print(f"NOTE  {rel}: not a converged BFGS run (see 07 status); largest free force component {free_force * 1000:.1f} meV/A")
    else:
        c = last.get_distance(0, 1, mic=True)
        check(1.15 < c < 1.3, f"{rel}: relaxed C2H2 has C-C {c:.3f} A")

# (5) reproduce E_int and E_ads
sc = OUT / "scan_pbe_vs_models.csv"
if sc.exists() and used["scan_top/clean_unrelaxed_k6"] and used["scan_top/gas_rigid"]:
    df = pd.read_csv(sc)
    e_c, e_g = ase_ry(used["scan_top/clean_unrelaxed_k6"]) * 13.605693123, ase_ry(used["scan_top/gas_rigid"]) * 13.605693123
    worst = 0.0
    for r in df.itertuples():
        e = ase_ry(used[f"scan_{r.site}/{r.site}_h{r.height_A:.1f}"]) * 13.605693123
        worst = max(worst, abs((e - e_c - e_g) - r.E_int_PBE_eV))
    check(worst < 6e-5, f"E_int(PBE) of {len(df)} scan points recomputed from ASE energies, largest difference {worst:.1e} eV")
rl = OUT / "relaxed_pbe_vs_models.csv"
if rl.exists() and used["relax_top/relax_clean"] and used["relax_bridge/relax_gas"]:
    df = pd.read_csv(rl)
    ry = 13.605693123
    ec, eg = ase_ry(used["relax_top/relax_clean"]) * ry, ase_ry(used["relax_bridge/relax_gas"]) * ry
    worst = max(abs(ase_ry(used[f"relax_{r.site}/relax_{r.site}"]) * ry - ec - eg - r.E_ads_PBE_relaxed_eV) for r in df.itertuples())
    check(worst < 6e-5, f"relaxed E_ads(PBE) of {len(df)} sites recomputed from ASE energies, largest difference {worst:.1e} eV")
print(f"\n{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
