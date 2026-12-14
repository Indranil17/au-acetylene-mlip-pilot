# %% check_batch_g  Independent check of 20_compare_batch_g.py (bulk scan, clean Au(211), eight single points)
# A different route from 20: ASE's espresso-out reader instead of regular expressions, and the PBE part of each single point obtained
# as [ASE energy] - [torch-dftd D3 at the same geometry] instead of QE's printed dispersion line. Per finished output: (1) no error
# block and one converged SCF (relaxation: BFGS converged); (2) ASE energy equals the last '!' energy; (3) the geometry used equals
# the staged geometry (up to a rigid z shift); (4) bulk: a0 refitted from ASE energies equals the table; (5) clean slab: bottom 18
# Au fixed and free-atom force within the threshold; (6) E_ads(PBE) of each single point recomputed from ASE energies and torch-dftd
# equals the table within 2 meV; (7) E_ads(PBE+D3) likewise. Missing outputs are skipped. Tests bookkeeping, not whether PBE is right.

from pathlib import Path
import csv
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
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch6"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "12_batchG"))
# Added on 3 Dec 2026, mirrors 20_compare_batch_g.py: CLEAN_PW (a pw.out) replaces r26b16's clean-slab output and CLEAN_PW_IN is the
# pw.in it was started from (for the staged-geometry check); no check is relaxed.
CLEAN_PW = os.environ.get("CLEAN_PW")
CLEAN_PW_IN = os.environ.get("CLEAN_PW_IN")
STAGE = HERE / "qe_inputs/r26y_b16b18"
MANIFEST = HERE / "results" / "06_batchB" / "manifest_au211_b16b18.csv"
A = HERE / "qe_outputs" / "batchA_fetch3"
D4 = HERE / "qe_outputs" / "r26y_fetch4"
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


tab = {r["calc"]: r for r in csv.DictReader(open(OUT / "au211_single_points.csv"))} if (OUT / "au211_single_points.csv").exists() else {}
summ = json.load(open(OUT / "batchG_summary.json")) if (OUT / "batchG_summary.json").exists() else {}
done, bulk = {}, {}
for r in csv.DictReader(open(MANIFEST)):
    n, f = r["calc_dir"], FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if CLEAN_PW and n == "c211_clean":
        f = Path(CLEAN_PW)
    if not f.exists() or "JOB DONE" not in f.read_text(errors="replace"):
        print(f"SKIP  {n}: not finished or not fetched yet")
        continue
    t = f.read_text(errors="replace")
    relax = r["kind"] == "clean_relax"
    nscf, nbang = t.count("convergence has been achieved"), len(re.findall(r"^!", t, re.M))
    check("Error in routine" not in t and nscf == nbang and ((("bfgs converged" in t) or ("End of BFGS" in t)) if relax else nbang == 1), f"{n}: finished, no error block, {nbang} energies, {nscf} converged SCFs" + (", BFGS converged" if relax else ""))
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    check(abs(ase_e(f) / U06["Ry"] - bang) < 1e-7, f"{n}: ASE energy equals the last '!' energy ({bang:.8f} Ry)")
    if r["kind"] == "bulk":
        bulk[float(n.replace("bulk_a", ""))] = ase_e(f)
        continue
    used = read(f, format="espresso-out", index=0)
    ref = read(Path(CLEAN_PW_IN) if (CLEAN_PW and n == "c211_clean") else STAGE / r["job"] / n / "pw.in", format="espresso-in")
    d = used.positions - ref.positions
    check(used.get_chemical_symbols() == ref.get_chemical_symbols() and np.abs(d).max() < 1e-4, f"{n}: geometry used equals the staged geometry (largest {np.abs(d).max():.1e} A)")
    done[n] = read(f, format="espresso-out", index=-1)
    if relax:
        z = done[n].positions[:, 2]
        fixed = sorted(range(len(done[n])), key=lambda i: z[i])[:18]
        free = [i for i in range(len(done[n])) if i not in fixed]
        first = read(f, format="espresso-out", index=0)
        mv = np.abs(done[n].positions[fixed] - first.positions[fixed]).max()
        fm = np.abs(done[n].get_forces()[free]).max() * 1000
        check(mv < 1e-4, f"{n}: the 18 fixed Au did not move (largest {mv:.1e} A)")
        check(fm <= 26.2, f"{n}: largest free-atom force component {fm:.1f} meV/A within the threshold")

if len(bulk) == 7:
    a = np.array(sorted(bulk))
    e = np.array([bulk[x] for x in a])
    i0 = int(np.argmin(e))
    sel = slice(max(0, i0 - 2), min(7, i0 + 3))
    c = np.polyfit(a[sel], e[sel], 2)
    a0 = -c[1] / (2 * c[0])
    check("bulk" in summ and abs(a0 - summ["bulk"]["a0_PBE_A"]) < 2e-3, f"bulk: a0 {a0:.4f} A refitted from ASE energies equals the table's {summ.get('bulk', {}).get('a0_PBE_A')}")

if "c211_clean" in done and tab:
    e_clean = ase_e(Path(CLEAN_PW) if CLEAN_PW else FETCH / "b16/c211_clean/pw.out")
    gas = ase_e(A / "relax_bridge/relax_gas/pw.out")
    d3_gas = ase_e(D4 / "b8/gas/pw.out") - ase_e(A / "relax_bridge/relax_gas/pw.out")      # QE+D3 total minus the earlier PBE total, gas (no D3 regex)
    d3_clean = d3_local(done["c211_clean"])
    for n, row in tab.items():
        if n not in done:
            continue
        e_s = ase_e(FETCH / "b17" / n / "pw.out") if (FETCH / "b17" / n / "pw.out").exists() else ase_e(FETCH / "b18" / n / "pw.out")
        e_pbe = (e_s - d3_local(done[n])) - e_clean - gas
        check(abs(e_pbe - float(row["E_ads_PBE_eV"])) < 2e-3, f"{n}: E_ads(PBE) {e_pbe:+.4f} eV from ASE energy minus torch-dftd D3 equals the table")
        # E_ads(PBE+D3) = [slab+C2H2 with D3] - [clean + D3(clean)] - [gas with D3]
        e_d3 = e_s - (e_clean + d3_clean) - (gas + d3_gas)
        check(abs(e_d3 - float(row["E_ads_PBE_D3_eV"])) < 2e-3, f"{n}: E_ads(PBE+D3) {e_d3:+.4f} eV recomputed equals the table")
print(f"\n{len(done) + len(bulk)} of 16 calculations checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
