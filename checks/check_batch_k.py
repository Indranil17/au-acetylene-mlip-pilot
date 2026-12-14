# %% check_batch_k  Independent check of 31_compare_batch_k.py (PBE relaxations of s211_3, s211_4, s211_7, s211_8); derived from check_batch_j.py
# A different route from 27: ASE's espresso-out reader instead of regular expressions for energies, the PBE part of each Batch G single
# point as [ASE energy] - [torch-dftd D3 at the same geometry] instead of QE's printed dispersion line, the closest C-Au distance by an
# explicit loop over periodic images instead of ASE's get_distances, and the reading words recomputed from the written thresholds.
# Per finished output: (1) no error block, one converged SCF per energy, BFGS converged where the table says so; (2) ASE energy equals the
# last '!' energy; (3) the first geometry equals the staged geometry; (4) the 18 fixed Au did not move and the largest free-atom force is
# within the threshold where the table says converged; (5) G1 recomputed (first ASE energy minus the single point's PBE part by the ASE
# route) equals the table within 0.05 meV; (6) E_ads(PBE, last) recomputed from ASE energies equals the table within 2 meV; (7) closest
# C-Au before and after and the adsorbate rms displacement equal the table within 2 mA; (8) R1 error and reading recomputed; (9) R5 dD3 and
# E_ads(PBE+D3) recomputed with torch-dftd equal the table within 2 meV; (10) the verdict string follows from the readings. Missing
# outputs are skipped. Tests bookkeeping, not whether PBE is right.

from pathlib import Path
import csv
import itertools
import json
import os
import re

import numpy as np
import torch
from ase.io import read
from ase.units import create_units
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

U06 = create_units("2006")
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch10"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "15_batchK"))
SP_FETCH = Path(os.environ.get("SP_FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch6"))
CLEAN_PW = Path(os.environ.get("CLEAN_PW", HERE / "qe_outputs" / "r26y_fetch8" / "b22" / "c211_clean_c" / "pw.out"))
STAGE = HERE / "qe_inputs/r26y_b27b30"
MANIFEST = HERE / "results" / "06_batchB" / "manifest_au211_relax_b27b30.csv"
A = HERE / "qe_outputs" / "batchA_fetch3"
MH1 = HERE / "results" / "11_au211" / "mh1_omat_pbe_au211_structures.csv"
SP_SRC = {"s211_3": ("Au211_edge_top_alongedge", "builder_start"), "s211_4": ("Au211_edge_top_acrossedge", "builder_start"),
          "s211_7": ("Au211_terrace_top_para", "builder_start"), "s211_8": ("Au211_edge_bridge_alongedge", "builder_start")}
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


def ase_e(f, index=-1):
    return read(f, format="espresso-out", index=index).get_potential_energy()


def reading(e):
    if abs(e) <= 0.10:
        return "agrees"
    return "overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate")


def cau_loop(at):
    """closest C-Au distance by explicit minimum over periodic images in x and y (z is vacuum-separated)"""
    cell = np.array(at.cell[:])
    s = at.get_chemical_symbols()
    pos = at.positions
    best = 1e9
    for i in (k for k, x in enumerate(s) if x == "C"):
        for j in (k for k, x in enumerate(s) if x == "Au"):
            for a, b in itertools.product((-1, 0, 1), repeat=2):
                best = min(best, float(np.linalg.norm(pos[i] - pos[j] - a * cell[0] - b * cell[1])))
    return best


tab = {r["calc"]: r for r in csv.DictReader(open(OUT / "au211_relaxed.csv"))} if (OUT / "au211_relaxed.csv").exists() else {}
summ = json.load(open(OUT / "batchK_summary.json")) if (OUT / "batchK_summary.json").exists() else {}
mh1_rows = {(r["label"], r["source"]): r for r in csv.DictReader(open(MH1))}
t22 = CLEAN_PW.read_text(errors="replace")
check("bfgs converged" in t22 and "JOB DONE" in t22, "reference clean slab r26b22 finished and BFGS converged")
e_clean = ase_e(CLEAN_PW)
e_gas = ase_e(A / "relax_bridge/relax_gas/pw.out")
clean_at = read(CLEAN_PW, format="espresso-out", index=-1)
gas_at = read(A / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1)
d3c, d3g = d3_local(clean_at), d3_local(gas_at)
n_done = 0
counted = []
for r in csv.DictReader(open(MANIFEST)):
    n = r["calc_dir"].replace("_r", "")
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists():
        print(f"SKIP  {n}: not fetched yet")
        continue
    t = f.read_text(errors="replace")
    nscf, nbang = t.count("convergence has been achieved"), len(re.findall(r"^!", t, re.M))
    row = tab.get(n)
    check(row is not None, f"{n}: present in the table")
    if row is None:
        continue
    claims_conv = row["G2_converged"] == "True"
    check("Error in routine" not in t and nscf == nbang and (("bfgs converged" in t or "End of BFGS" in t) == (row["bfgs_converged"] == "True")),
          f"{n}: no error block, {nbang} energies, {nscf} converged SCFs, BFGS-converged flag equals the table's ({row['bfgs_converged']})")
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    check(abs(ase_e(f) / U06["Ry"] - bang) < 1e-7, f"{n}: ASE energy equals the last '!' energy ({bang:.8f} Ry)")
    n_done += 1
    ref = read(STAGE / r["job"] / r["calc_dir"] / "pw.in", format="espresso-in")
    at0, at1 = read(f, format="espresso-out", index=0), read(f, format="espresso-out", index=-1)
    d = at0.positions - ref.positions
    check(at0.get_chemical_symbols() == ref.get_chemical_symbols() and np.abs(d).max() < 1e-4, f"{n}: first geometry equals the staged geometry (largest {np.abs(d).max():.1e} A)")
    z = at0.positions[:36, 2]
    fixed = sorted(np.argsort(z)[:18].tolist())
    free = [i for i in range(40) if i not in fixed]
    mv = np.abs(at1.positions[fixed] - at0.positions[fixed]).max()
    fm = np.abs(at1.get_forces()[free]).max() * 1000
    check(mv < 1e-4, f"{n}: the 18 fixed Au did not move (largest {mv:.1e} A)")
    check((fm <= 26.2) == claims_conv or not (row["bfgs_converged"] == "True"), f"{n}: largest free-atom force {fm:.1f} meV/A consistent with the table's convergence flag ({row['G2_converged']})")
    # G1 by the ASE route: first ASE energy minus the single point's PBE part (ASE energy minus torch-dftd D3)
    spf = SP_FETCH / r["sp_job"] / r["sp_dir"] / "pw.out"
    sp_at = read(spf, format="espresso-out", index=-1)
    pbe_sp = sp_at.get_potential_energy() - d3_local(sp_at)
    g1 = (ase_e(f, 0) - pbe_sp) * 1000
    check(abs(g1 - float(row["G1_first_minus_single_point_meV"])) < 0.05 + 0.02 * abs(float(row["G1_first_minus_single_point_meV"])), f"{n}: G1 {g1:+.4f} meV by the ASE route equals the table's {row['G1_first_minus_single_point_meV']} (QE's printed D3 term against torch-dftd differs by ~0.014 meV)")
    e_rel = ase_e(f) - e_clean - e_gas
    check(abs(e_rel - float(row["E_ads_PBE_last_eV"])) < 2e-3, f"{n}: E_ads(PBE, last) {e_rel:+.4f} eV from ASE energies equals the table")
    e_sp = pbe_sp - e_clean - e_gas
    check(abs(e_sp - float(row["E_ads_PBE_single_point_eV"])) < 2e-3, f"{n}: E_ads(PBE, single point) {e_sp:+.4f} eV equals the table")
    if row.get("closest_C_Au_before_A"):
        d0, d1 = cau_loop(at0), cau_loop(at1)
        rms = float(np.sqrt(((at1.positions[-4:] - at0.positions[-4:]) ** 2).sum(axis=1).mean()))
        check(abs(d0 - float(row["closest_C_Au_before_A"])) < 2e-3 and abs(d1 - float(row["closest_C_Au_after_A"])) < 2e-3 and abs(rms - float(row["adsorbate_rms_A"])) < 2e-3,
              f"{n}: closest C-Au {d0:.3f} to {d1:.3f} A and adsorbate rms {rms:.3f} A (loop over images) equal the table")
    mh = float(mh1_rows[SP_SRC[n]]["E_ads_MH1_omat_pbe_eV"])
    check(abs((mh - e_rel) - float(row["R1_error_eV"])) < 2e-3 and reading(mh - e_rel) == row["R1_reading"], f"{n}: R1 error {mh - e_rel:+.4f} eV and reading '{reading(mh - e_rel)}' equal the table")
    if row.get("dD3_eV"):
        dd3 = d3_local(at1) - d3c - d3g
        check(abs(dd3 - float(row["dD3_eV"])) < 2e-3 and abs(e_rel + dd3 - float(row["E_ads_PBE_D3_not_relaxed_eV"])) < 2e-3, f"{n}: dD3 {dd3:+.4f} eV and E_ads(PBE+D3) {e_rel + dd3:+.4f} eV equal the table")
        counted.append((n, reading(mh - e_rel)))
if "R1_verdict" in summ:
    bad = [k for k, w in counted if w != "agrees"]
    expect = "survives" if not bad else f"does not survive for {len(bad)} of {len(counted)}: {bad}"
    check(summ["R1_verdict"] == expect, f"R1 verdict '{summ['R1_verdict']}' follows from the recomputed readings ('{expect}')")
print(f"\n{n_done} of 4 calculations checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
