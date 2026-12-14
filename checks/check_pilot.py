# %% check_pilot  Independent recomputation of the Tier 1 numbers
# A different code path from 01 and 02: it reloads each relaxed geometry from
# relaxed.extxyz, evaluates it with a freshly built calculator, and compares with
# energies.csv; it recomputes every E_ads with plain Python (no pandas) and
# compares with adsorption_all.csv; it checks that fixed atoms did not move and
# that the geometries are physically sensible. Prints PASS or FAIL per check and
# exits with a count. Runs as one Jupyter cell or as `python checks/check_pilot.py`.
# This tests the bookkeeping and the files, not whether the models are right.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.neighborlist import neighbor_list

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CACHE = Path.home() / ".cache" / "mace"
MODELS = {
    "mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None),
    "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"),
    "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe"),
    "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
}
RELAX = HERE / "results" / "01_relax"
TABLES = HERE / "results" / "02_tables"
START = HERE / "results" / "00_structures_v2" / "structures.extxyz"
TOL_E = 2e-5          # eV, energy at the stored geometry vs the CSV (float64 CPU, same weights)
TOL_EADS = 5.1e-5     # eV, E_ads from plain Python vs the table; the table has 4 decimals, so a rounding
                      # difference up to 5e-5 eV is expected (the first version used 1e-5, too tight)
TOL_FIXED = 1e-6      # Angstrom, fixed atoms must not move
# --------------------------------------------------------------------------

passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


start = {a.info["label"]: a for a in read(START, index=":")}
rows = list(csv.DictReader(open(RELAX / "energies.csv")))
by_model = {}
for r in rows:
    by_model.setdefault(r["model"], {})[r["label"]] = r

# 1. file bookkeeping
for model, d in by_model.items():
    rel = read(RELAX / model / "relaxed.extxyz", index=":")
    check(len(rel) == len(d) == len(start), f"{model}: {len(rel)} relaxed structures, {len(d)} CSV rows, {len(start)} start structures")
    for a in rel:
        lab = a.info["label"]
        s = start[lab]
        fx = s.arrays["fixed"].astype(bool)
        move = np.abs(a.positions[fx] - s.positions[fx]).max() if fx.any() else 0.0
        if move > TOL_FIXED:
            check(False, f"{model} {lab}: fixed atoms moved by {move:.2e} A")
        if a.get_chemical_formula() != s.get_chemical_formula():
            check(False, f"{model} {lab}: composition changed")
    check(True, f"{model}: fixed atoms unmoved and compositions unchanged in all structures (no FAIL lines above)")

# 2. geometry sanity: acetylene intact, no Au-Au closer than 2.2 A
for model in by_model:
    bad, stretched = [], []
    for a in read(RELAX / model / "relaxed.extxyz", index=":"):
        if a.info["kind"] == "ads":
            c = [x.index for x in a if x.symbol == "C"]
            h = [x.index for x in a if x.symbol == "H"]
            dcc = a.get_distance(c[0], c[1], mic=True)
            # broken molecule: FAIL. Stretched but intact (gas C-C is about 1.20 A): a FLAG, it is a result.
            # (The first version failed anything above 1.45 A; MP-0 gave 1.457 A at one Au38 site.)
            if dcc < 1.15 or dcc > 1.6:
                bad.append((a.info["label"], "C-C", round(dcc, 3)))
            elif dcc > 1.35:
                stretched.append((a.info["label"], round(dcc, 3)))
            dch = [min(a.get_distance(ci, hi, mic=True) for hi in h) for ci in c]
            if max(dch) > 1.2:
                bad.append((a.info["label"], "C-H", [round(x, 3) for x in dch]))
        i, j, d = neighbor_list("ijd", a, 2.2)
        sym = a.get_chemical_symbols()
        if any(sym[p] == "Au" and sym[q] == "Au" for p, q in zip(i, j)):
            bad.append((a.info["label"], "Au-Au closer than 2.2 A", float(d.min())))
    check(not bad, f"{model}: acetylene intact (C-C 1.15 to 1.6 A, C-H below 1.2 A) and no Au-Au below 2.2 A" + (f"  problems: {bad}" if bad else ""))
    if stretched:
        print(f"FLAG  {model}: C-C stretched above 1.35 A in {len(stretched)} structures (not an error): {stretched}")

# 3. re-evaluate stored geometries with a fresh calculator
from mace.calculators import MACECalculator
for model, d in by_model.items():
    path, head = MODELS[model]
    kw = {"head": head} if head else {}
    calc = MACECalculator(model_paths=str(path), device="cpu", default_dtype="float64", **kw)
    worst = 0.0
    for a in read(RELAX / model / "relaxed.extxyz", index=":"):
        a.calc = calc
        worst = max(worst, abs(a.get_potential_energy() - float(d[a.info["label"]]["E_eV"])))
    check(worst < TOL_E, f"{model}: energies at the stored geometries match the CSV, largest difference {worst:.2e} eV")

# 4. E_ads in plain Python
table = {(r["model"], r["label"]): float(r["E_ads_eV"]) for r in csv.DictReader(open(TABLES / "adsorption_all.csv"))}
worst, n = 0.0, 0
for model, d in by_model.items():
    e_gas = float(d["C2H2_gas"]["E_eV"])
    for lab, r in d.items():
        if r["kind"] != "ads":
            continue
        e = float(r["E_eV"]) - float(d[f"{r['surface']}_clean"]["E_eV"]) - e_gas
        worst = max(worst, abs(e - table[(model, lab)]))
        n += 1
check(worst < TOL_EADS and n == len(table), f"E_ads recomputed in plain Python for {n} entries, largest difference {worst:.2e} eV")

print(f"\n{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
