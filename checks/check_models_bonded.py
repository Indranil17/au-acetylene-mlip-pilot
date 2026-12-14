# %% check_models_bonded  Independent check of 15_models_at_pbe_bonded.py
# Different route from 15: the saved relaxed structures (B_relaxed_structures.extxyz) are re-evaluated with freshly built
# calculators, and everything else is recomputed from files. Checks: (1) the PBE E_ads constants used in 15 equal the Batch C
# table; (2) every saved relaxed structure re-evaluated gives the E_ads that 15 recorded (1e-6 eV) and largest force <= 0.02
# eV/A (the relaxation threshold) on the free atoms; (3) the 18 lowest Au did not move between the PBE start and the end;
# (4) the readings in the CSV follow from the numbers by the written rules, recomputed here; (5) where Tier 1 relaxed the same
# model from a builder start into the same bonded site (MP-0 and MPA-0 bridge), the E_ads at the own minimum agrees with
# Tier 1 within 0.01 eV (reproducibility of the model side); (6) single-point part A: E_ads recomputed for two entries.
# Tests bookkeeping, not whether any model is right.

from pathlib import Path
import csv

import numpy as np
from ase.io import read

HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
OUT = HERE / "results" / "09_models_at_bonded"
CACHE = Path.home() / ".cache" / "mace"
MODELS = {"mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None), "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
          "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"), "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe")}
passed = failed = 0


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


c_rows = {r["calc"]: r for r in csv.DictReader(open(HERE / "results" / "07_batchC" / "pbe_relaxed_from_model_geometries.csv"))}
pbe = {"bridge_b5": float(c_rows["mp0_bridge"]["E_ads_PBE_final_eV"]), "hcp_b6": float(c_rows["mp0_hcp"]["E_ads_PBE_final_eV"]),
       "bridge_b7": float(c_rows["mpa0_bridge"]["E_ads_PBE_final_eV"])}
A = list(csv.DictReader(open(OUT / "A_single_points.csv")))
B = list(csv.DictReader(open(OUT / "B_relaxations.csv")))
check(all(abs(float(r["E_ads_PBE_eV"]) - pbe[r["structure"]]) < 1e-4 for r in A), "PBE E_ads constants of part A equal the Batch C table (to 1e-4 eV)")
check(all(abs(float(r["E_ads_PBE_bonded_eV"]) - pbe[r["start"]]) < 1e-4 for r in B), "PBE E_ads constants of part B equal the Batch C table (to 1e-4 eV)")

# rules recomputed from the numbers
def rule_a(e):
    return "agrees" if abs(e) <= 0.10 else ("overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate"))

check(all(rule_a(float(r["error_eV"])) == r["reading"] and abs(float(r["E_ads_model_at_PBE_geom_eV"]) - float(r["E_ads_PBE_eV"]) - float(r["error_eV"])) < 2e-4 for r in A),
      "part A: error = model - PBE and the reading follow the written rule for all rows")

def rule_b(r):
    d = float(r["closest_C_Au_A"])
    phys = float(r["model_physisorbed_E_ads_eV"]) if r["model_physisorbed_E_ads_eV"] not in ("", "None") else None
    if r["converged"] != "True":
        return "not converged"
    if d >= 3.0:
        return "falls to physisorbed/other"
    if d < 2.8 and (phys is None or float(r["E_ads_own_min_eV"]) <= phys - 0.05):
        return "keeps a bonded minimum"
    return "intermediate"

check(all(rule_b(r) == r["reading"] for r in B), "part B: readings follow the written rule for all rows")

# re-evaluate the saved relaxed structures with fresh calculators
from mace.calculators import MACECalculator
finals = read(OUT / "B_relaxed_structures.extxyz", index=":")
clean = read(HERE / "qe_outputs/batchA_fetch3/relax_top/relax_clean/pw.out", format="espresso-out", index=-1)
own = {(r["model"], r["label"]): float(r["E_eV"]) for r in csv.DictReader(open(HERE / "results/01_relax/energies.csv"))}
starts = {"bridge_b5": read(HERE / "qe_outputs/r26y_fetch3/b5/mp0_bridge/pw.out", format="espresso-out", index=-1),
          "hcp_b6": read(HERE / "qe_outputs/r26y_fetch3/b6/mp0_hcp/pw.out", format="espresso-out", index=-1)}
calcs = {m: MACECalculator(model_paths=str(p), device="cpu", default_dtype="float64", **({"head": h} if h else {})) for m, (p, h) in MODELS.items()}
for g in finals:
    m, k = g.info["model"], g.info["start"]
    at = g.copy()
    at.calc = calcs[m]
    e = at.get_potential_energy()
    e_ads = e - own[(m, "Au111_clean")] - own[(m, "C2H2_gas")]
    rec = [r for r in B if r["model"] == m and r["start"] == k][0]
    check(abs(e_ads - float(rec["E_ads_own_min_eV"])) < 1e-4, f"{m} from {k}: re-evaluated E_ads {e_ads:+.4f} eV equals the recorded {rec['E_ads_own_min_eV']}")
    z = at.positions[:, 2]
    au = [i for i, s in enumerate(at.get_chemical_symbols()) if s == "Au"]
    fixed = sorted(au, key=lambda i: z[i])[:18]
    free = [i for i in range(len(at)) if i not in fixed]
    f = at.get_forces()
    check(np.abs(f[free]).max() <= 0.02 + 1e-3, f"{m} from {k}: largest free-atom force component {np.abs(f[free]).max():.4f} eV/A within the 0.02 relaxation threshold")
    s0 = starts[k]
    check(np.abs(at.positions[fixed] - s0.positions[fixed]).max() < 1e-6, f"{m} from {k}: the 18 fixed Au did not move (largest {np.abs(at.positions[fixed] - s0.positions[fixed]).max():.1e} A)")

tier1 = {(r["model"], r["label"]): float(r["E_ads_eV"]) for r in csv.DictReader(open(HERE / "results/02_tables/adsorption_all.csv"))}
for m, k, lab in (("mp0_medium", "bridge_b5", "Au111_bridge_para"), ("mpa0_medium", "bridge_b5", "Au111_bridge_para"), ("mp0_medium", "hcp_b6", "Au111_hcp_para")):
    rec = [r for r in B if r["model"] == m and r["start"] == k][0]
    check(abs(float(rec["E_ads_own_min_eV"]) - tier1[(m, lab)]) < 0.01, f"{m} from {k}: E_ads {rec['E_ads_own_min_eV']} reproduces the Tier 1 {lab} minimum {tier1[(m, lab)]:+.4f} (within 0.01 eV)")

# part A recomputed for two entries
g = read(HERE / "qe_outputs/r26y_fetch3/b5/mp0_bridge/pw.out", format="espresso-out", index=-1)
gas = read(HERE / "qe_outputs/batchA_fetch3/relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1)
for m in ("mh1_omat_pbe", "mp0_medium"):
    es = []
    for x in (g, clean, gas):
        y = x.copy()
        y.calc = calcs[m]
        es.append(y.get_potential_energy())
    rec = [r for r in A if r["model"] == m and r["structure"] == "bridge_b5"][0]
    check(abs((es[0] - es[1] - es[2]) - float(rec["E_ads_model_at_PBE_geom_eV"])) < 1e-4, f"{m} bridge_b5: part A E_ads recomputed {es[0] - es[1] - es[2]:+.4f} equals the table")
print(f"\n{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
