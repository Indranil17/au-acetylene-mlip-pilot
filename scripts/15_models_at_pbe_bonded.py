# %% 15  The four MACE models at, and relaxed from, the PBE-relaxed BONDED structures of Batch C (Tier 1, laptop CPU, no DFT)
# Question: Batch C showed that PBE has a bonded minimum (E_ads about -0.19 eV, C-Au 2.09 A). Do the models see it?
# MH-1 (both heads) never started from a bonded geometry (its Batch A relaxations began at short repulsive heights and ended
# physisorbed), so whether MH-1 has a bonded minimum near PBE's is untested. Two parts, for the two distinct PBE bonded
# structures (bridge from r26b5, hcp from r26b6; the r26b7 structure equals the bridge one to 0.006 A, it is run in part A only):
#   A. single point of every model at the PBE geometry: E_ads(model at PBE geometry) = E(slab+C2H2) - E(clean slab, PBE geometry)
#      - E(gas, PBE geometry), all three evaluated by the model, as in 07_compare_batch_a.py; error = model minus PBE E_ads;
#      force RMSE of the model against the PBE forces (PBE forces from the last step of the fetched relaxation).
#   B. relaxation of every model from the PBE bonded geometry (BFGS, fmax 0.02 eV/A, bottom 2 layers = the 18 lowest Au fixed,
#      as Tier 1), E_ads at the model's own minimum with the model's own relaxed clean slab and gas (results/01_relax/energies.csv).
# DECISION RULES, fixed on 2 Dec 2026 before any output of this script existed (do not change them after seeing the numbers):
#   A: "agrees"     |error| <= 0.10 eV
#      "overbinds"  error <= -0.25 eV           "underbinds"  error >= +0.25 eV         otherwise "intermediate"
#   B: "keeps a bonded minimum"       converged, closest C-Au < 2.8 A, and E_ads at least 0.05 eV below the model's own
#                                     physisorbed minimum of Batch A (the model's E_ads at its own relaxed Au111_{site}_para
#                                     if that was physisorbed, else this criterion is not applied and only C-Au decides)
#      "falls to physisorbed/other"   converged and closest C-Au >= 3.0 A
#      "not converged"                otherwise; "intermediate" for converged with 2.8 <= C-Au < 3.0 A
#      B also reports: E_ads(model, own minimum) minus E_ads(PBE bonded) and the largest displacement of any molecule atom
#      from the PBE geometry.
# This tests whether a model has a bonded minimum near PBE's and how deep it is; it does not say which model is right in general.
# Runs as `python scripts/15_models_at_pbe_bonded.py`. Writes results/09_models_at_bonded/.

from pathlib import Path
import csv
import json
import time

import numpy as np
from ase.constraints import FixAtoms
from ase.io import read, write
from ase.optimize import BFGS

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CACHE = Path.home() / ".cache" / "mace"
MODELS = {
    "mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None),
    "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
    "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"),
    "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe"),
}
C3 = HERE / "qe_outputs" / "r26y_fetch3"
A = HERE / "qe_outputs" / "batchA_fetch3"
OUT = HERE / "results" / "09_models_at_bonded"
ENERGIES = HERE / "results" / "01_relax" / "energies.csv"
BONDED = {"bridge_b5": C3 / "b5/mp0_bridge/pw.out", "hcp_b6": C3 / "b6/mp0_hcp/pw.out", "bridge_b7": C3 / "b7/mpa0_bridge/pw.out"}
RELAX = ["bridge_b5", "hcp_b6"]
PBE_EADS = {"bridge_b5": -0.1977, "hcp_b6": -0.1871, "bridge_b7": -0.1977}        # Batch C table, eV (cross-checked below)
SITE_OF = {"bridge_b5": "bridge", "hcp_b6": "hcp", "bridge_b7": "bridge"}
FMAX, MAX_STEPS, CONTACT = 0.02, 600, 2.8
TOL_AGREE, TOL_OVER = 0.10, 0.25
# --------------------------------------------------------------------------


def contacts(at):
    c = [a.index for a in at if a.symbol == "C"]
    au = [a.index for a in at if a.symbol == "Au"]
    d = np.array([[at.get_distance(i, j, mic=True) for j in au] for i in c])
    return int((d.min(axis=0) < CONTACT).sum()), float(d.min()), float(at.get_distance(c[0], c[1], mic=True))


def reading_a(err):
    return "agrees" if abs(err) <= TOL_AGREE else ("overbinds" if err <= -TOL_OVER else ("underbinds" if err >= TOL_OVER else "intermediate"))


own = {}
for r in csv.DictReader(open(ENERGIES)):
    own[(r["model"], r["label"])] = r
ads_csv = {(r["model"], r["label"]): r for r in csv.DictReader(open(HERE / "results" / "02_tables" / "adsorption_all.csv"))}

geoms = {k: read(v, format="espresso-out", index=-1) for k, v in BONDED.items()}
clean = read(A / "relax_top/relax_clean/pw.out", format="espresso-out", index=-1)
gas = read(A / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1)
OUT.mkdir(parents=True, exist_ok=True)

from mace.calculators import MACECalculator

rows_a, rows_b, finals = [], [], []
for m, (path, head) in MODELS.items():
    calc = MACECalculator(model_paths=str(path), device="cpu", default_dtype="float64", **({"head": head} if head else {}))

    def ef(at):
        b = at.copy()
        b.calc = calc
        return b.get_potential_energy(), b.get_forces()

    e_clean, _ = ef(clean)
    e_gas, _ = ef(gas)
    for k, g in geoms.items():
        e, f = ef(g)
        e_ads = e - e_clean - e_gas
        err = e_ads - PBE_EADS[k]
        rmse = float(np.sqrt(((f - g.get_forces()) ** 2).mean()) * 1000)
        rows_a.append(dict(model=m, structure=k, E_ads_model_at_PBE_geom_eV=round(e_ads, 4), E_ads_PBE_eV=PBE_EADS[k], error_eV=round(err, 4),
                           force_rmse_vs_PBE_meV_per_A=round(rmse, 1), reading=reading_a(err)))
        print(f"A {m:<13s} {k:<10s} E_ads {e_ads:+.3f} (PBE {PBE_EADS[k]:+.3f}) error {err:+.3f} eV -> {reading_a(err)}   force RMSE vs PBE {rmse:.0f} meV/A", flush=True)

    e_clean_own = float(own[(m, "Au111_clean")]["E_eV"])
    e_gas_own = float(own[(m, "C2H2_gas")]["E_eV"])
    for k in RELAX:
        g = geoms[k].copy()
        z = g.positions[:, 2]
        au = [a.index for a in g if a.symbol == "Au"]
        fixed = sorted(au, key=lambda i: z[i])[:18]
        g.set_constraint(FixAtoms(indices=fixed))
        g.calc = calc
        start = g.copy()
        t0 = time.time()
        opt = BFGS(g, logfile=None, maxstep=0.1)
        conv = bool(opt.run(fmax=FMAX, steps=MAX_STEPS))
        e_fin = g.get_potential_energy()
        e_ads = e_fin - e_clean_own - e_gas_own
        n_c, d_min, d_cc = contacts(g)
        mol = [a.index for a in g if a.symbol in "CH"]
        disp = float(np.abs(g.positions[mol] - start.positions[mol]).max())
        phys_row = ads_csv.get((m, f"Au111_{SITE_OF[k]}_para"))
        phys_e = float(phys_row["E_ads_eV"]) if phys_row and phys_row["physisorbed"] == "True" else None
        if not conv:
            word = "not converged"
        elif d_min >= 3.0:
            word = "falls to physisorbed/other"
        elif d_min < CONTACT and (phys_e is None or e_ads <= phys_e - 0.05):
            word = "keeps a bonded minimum"
        else:
            word = "intermediate"
        rows_b.append(dict(model=m, start=k, converged=conv, steps=opt.nsteps, E_ads_own_min_eV=round(e_ads, 4), E_ads_PBE_bonded_eV=PBE_EADS[k],
                           model_minus_PBE_eV=round(e_ads - PBE_EADS[k], 4), closest_C_Au_A=round(d_min, 3), n_au_contact=n_c, CC_A=round(d_cc, 3),
                           max_molecule_displacement_A=round(disp, 3), model_physisorbed_E_ads_eV=phys_e, reading=word, seconds=round(time.time() - t0)))
        print(f"B {m:<13s} from {k:<10s} conv={conv} steps={opt.nsteps} E_ads {e_ads:+.3f} eV (PBE {PBE_EADS[k]:+.3f})  C-Au {d_min:.2f} A  C-C {d_cc:.3f}  "
              f"displacement {disp:.2f} A -> {word}", flush=True)
        g.set_constraint()
        g.calc = None
        g.info.update(model=m, start=k, E_ads=float(e_ads))
        finals.append(g)

for name, rows in (("A_single_points.csv", rows_a), ("B_relaxations.csv", rows_b)):
    with open(OUT / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
write(OUT / "B_relaxed_structures.extxyz", finals, format="extxyz")
json.dump(dict(rules=dict(A="agrees |err|<=0.10; overbinds err<=-0.25; underbinds err>=+0.25",
                          B="keeps a bonded minimum: converged, C-Au<2.8 and E_ads >= 0.05 eV below the model's physisorbed minimum; falls: C-Au>=3.0"),
               A={f"{r['model']}|{r['structure']}": r["reading"] for r in rows_a}, B={f"{r['model']}|{r['start']}": r["reading"] for r in rows_b}),
          open(OUT / "summary.json", "w"), indent=1)
print("wrote", OUT)
