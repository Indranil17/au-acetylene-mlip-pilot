# %% check_ktest  Independent check of 30_compare_ktest.py (k-point test b31 to b36). A different route: ASE's espresso-out reader for energies
# and geometries instead of regular expressions, the staged inputs and the final geometries of the source relaxations compared position by
# position, the k mesh read from each pw.in, and the verdict recomputed from the written thresholds (K2).
# Per finished output: (1) no error block, JOB DONE, one converged SCF; (2) ASE energy equals the last '!' energy; (3) the geometry of the output
# equals the staged pw.in AND the final geometry of the relaxation it came from (1e-6 A), the k mesh in pw.in equals the manifest; (4) the table's
# energy per mesh equals ASE's within 1e-5 eV. Then: (5) K1 control minus the relaxation's last ASE energy equals the table within 0.01 meV;
# (6) every E_ads and difference of the table recomputed from ASE energies within 0.1 meV; (7) the verdict string follows from the thresholds
# (0.010 eV for 13x11 against 7x6, 0.005 eV for 13x11 against 10x8); (8) the R1 words of K3 recomputed. Missing outputs are skipped.
# Tests bookkeeping, not whether PBE or the mesh is right.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np
from ase.io import read
from ase.units import create_units

U06 = create_units("2006")
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch11"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "16_ktest"))
STAGE = HERE / "qe_inputs/r26y_b31b36"
MANIFEST = HERE / "results" / "06_batchB" / "manifest_au211_ktest_b31b36.csv"
CR = HERE / "qe_outputs"
RELAX_OUT = {"c211_clean": CR / "r26y_fetch8/b22/c211_clean_c/pw.out", "s211_2": CR / "r26y_fetch9/b24/s211_2_r/pw.out",
             "s211_6": CR / "r26y_fetch9/b26/s211_6_r/pw.out"}
GAS = CR / "batchA_fetch3" / "relax_bridge" / "relax_gas" / "pw.out"
MH1 = HERE / "results" / "11_au211" / "mh1_omat_pbe_au211_structures.csv"
SP_SRC = {"s211_2": ("Au211_terrace_top_para", "MP0_start"), "s211_6": ("Au211_edge_bridge_acrossedge", "MP0_start")}
MESHES, ADS = ["k7x6", "k10x8", "k13x11"], ["s211_2", "s211_6"]
passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


def ase_e(f, index=-1):
    return read(f, format="espresso-out", index=index).get_potential_energy()


def reading(e):
    if abs(e) <= 0.10:
        return "agrees"
    return "overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate")


summ = json.load(open(OUT / "ktest_summary.json")) if (OUT / "ktest_summary.json").exists() else {}
eads_tab = {r["structure"]: r for r in csv.DictReader(open(OUT / "ktest_eads.csv"))} if (OUT / "ktest_eads.csv").exists() else {}
en_tab = {(r["structure"], r["mesh"]): r for r in csv.DictReader(open(OUT / "ktest_energies.csv"))} if (OUT / "ktest_energies.csv").exists() else {}
mh1_rows = {(r["label"], r["source"]): r for r in csv.DictReader(open(MH1))}
e_gas = ase_e(GAS)
E = {}
n_done = 0
for r in csv.DictReader(open(MANIFEST)):
    st, mk = r["structure"], r["mesh"]
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    tag = f"{st} {mk}"
    if not f.exists():
        print(f"SKIP  {tag}: not fetched yet")
        continue
    t = f.read_text(errors="replace")
    check("Error in routine" not in t and "JOB DONE" in t and t.count("convergence has been achieved") == 1 and len(re.findall(r"^!", t, re.M)) == 1,
          f"{tag}: no error block, JOB DONE, one converged SCF")
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    e = ase_e(f)
    check(abs(e / U06["Ry"] - bang) < 1e-7, f"{tag}: ASE energy equals the last '!' energy ({bang:.8f} Ry)")
    n_done += 1
    pin = STAGE / r["job"] / r["calc_dir"] / "pw.in"
    ref = read(pin, format="espresso-in")
    at = read(f, format="espresso-out", index=0)
    src = read(RELAX_OUT[st], format="espresso-out", index=-1)
    same = at.get_chemical_symbols() == ref.get_chemical_symbols() == src.get_chemical_symbols()
    d1 = np.abs(at.positions - ref.positions).max() if same else float("inf")
    d2 = np.abs(at.positions - src.positions).max() if same else float("inf")
    km = re.search(r"K_POINTS automatic\s*\n\s*(\d+)\s+(\d+)\s+(\d+)", pin.read_text())
    check(d1 < 1e-6 and d2 < 1e-6 and same,
          f"{tag}: geometry equals the staged pw.in ({d1:.1e} A) and the final geometry of the source relaxation ({d2:.1e} A)")
    check("x".join(km.groups()) == r["kmesh"] and f"k{km.group(1)}x{km.group(2)}" == mk.replace("k13x11", "k13x11"), f"{tag}: k mesh in pw.in {'x'.join(km.groups())} equals the manifest {r['kmesh']}")
    row = en_tab.get((st, mk))
    check(row is not None and abs(float(row["E_total_eV"]) / 13.605693123 - e / U06["Ry"]) < 1e-6, f"{tag}: table energy equals the ASE energy ({bang:.8f} Ry; compared in Ry because ASE and the script use different eV per Ry)")
    E[(st, mk)] = e
for st, src in RELAX_OUT.items():
    if (st, "k7x6") in E and st in summ.get("K1", {}):
        d = (E[(st, "k7x6")] - ase_e(src)) * 1000
        check(abs(d - summ["K1"][st]["control_minus_last_relaxation_meV"]) < 0.01, f"{st}: K1 control minus the relaxation's last energy {d:+.4f} meV equals the table")
ea = {}
for st in ADS:
    for mk in MESHES:
        if (st, mk) in E and ("c211_clean", mk) in E:
            ea[(st, mk)] = E[(st, mk)] - E[("c211_clean", mk)] - e_gas
    for mk in MESHES:
        if (st, mk) in ea and st in eads_tab and eads_tab[st].get(f"E_ads_{mk}_eV"):
            check(abs(ea[(st, mk)] - float(eads_tab[st][f"E_ads_{mk}_eV"])) < 1e-4, f"{st}: E_ads({mk}) {ea[(st, mk)]:+.4f} eV from ASE energies equals the table")
    for key, (a, b) in {"10x8_minus_7x6": ("k10x8", "k7x6"), "13x11_minus_7x6": ("k13x11", "k7x6"), "13x11_minus_10x8": ("k13x11", "k10x8")}.items():
        if (st, a) in ea and (st, b) in ea and st in summ.get("K2", {}) and key in summ["K2"][st]:
            check(abs((ea[(st, a)] - ea[(st, b)]) - summ["K2"][st][key]) < 1e-4, f"{st}: {key} {ea[(st, a)] - ea[(st, b)]:+.4f} eV equals the table")
if all((st, m) in ea for st in ADS for m in MESHES) and "verdict" in summ.get("K2", {}):
    c1 = all(abs(ea[(st, "k13x11")] - ea[(st, "k7x6")]) <= 0.010 for st in ADS)
    c2 = all(abs(ea[(st, "k13x11")] - ea[(st, "k10x8")]) <= 0.005 for st in ADS)
    exp = "7x6x1 adequate" if (c1 and c2) else ("7x6x1 not adequate, 10x8 and 13x11 agree" if c2 else "not converged within 13x11")
    check(summ["K2"]["verdict"].startswith(exp), f"K2 verdict '{summ['K2']['verdict']}' follows from the thresholds ('{exp}')")
for st in ADS:
    if st in summ.get("K3", {}).get("R1", {}) and (st, "k7x6") in ea and (st, "k13x11") in ea:
        mh = float(mh1_rows[SP_SRC[st]]["E_ads_MH1_omat_pbe_eV"])
        x = summ["K3"]["R1"][st]
        check(abs((mh - ea[(st, "k13x11")]) - x["R1_error_13x11"]) < 1e-4 and reading(mh - ea[(st, "k13x11")]) == x["reading_13x11"] and reading(mh - ea[(st, "k7x6")]) == x["reading_7x6"],
              f"{st}: K3 R1 error {mh - ea[(st, 'k13x11')]:+.4f} eV and words ('{reading(mh - ea[(st, 'k7x6')])}' to '{reading(mh - ea[(st, 'k13x11')])}') equal the table")
print(f"\n{n_done} of 9 calculations checked")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
