# %% 09  PBE single points at the models' OWN minima: are the deep MP-0 and MPA-0 minima real in PBE?
# Reads qe_outputs/r26y_fetch2/{b3,b4}/<calc>/pw.out (raw copy of the r26y results) and the PBE references of
# Batch A (relaxed clean slab and relaxed gas, qe_outputs/batchA_fetch3). For each of six model-relaxed geometries
# (MP-0 and MPA-0 at top, bridge, hcp):
#   E_ads(PBE at the model geometry) = E(slab+C2H2) - E(clean slab, PBE relaxed) - E(C2H2, PBE relaxed)
#   error = E_ads(model at its own minimum) - E_ads(PBE at that geometry)   (negative = the model overbinds)
#   PBE forces on the atoms at that geometry (a real shared minimum would have small PBE forces).
# DECISION RULE, fixed on 2 Dec 2026 before any of these outputs existed (do not change it after seeing them):
#   "minimum confirmed" : |error| <= 0.25 eV AND largest PBE force component <= 0.25 eV/A
#   "spurious"          : error < -0.25 eV  (the model binds at least 0.25 eV more than PBE does at that geometry)
#   "unclear"           : everything else
# Also: the MP-0 top point repeats the geometry already run in the test cell; the two PBE total energies should agree.
# Runs as one Jupyter cell or as `python scripts/09_compare_batch_b.py`. Not checked independently until check_batch_b.py agrees.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch2"))
REF = HERE / "qe_outputs" / "batchA_fetch3"
TEST_CELL = HERE / "qe_outputs" / "test_cell_v2" / "ads_e50_k6" / "pw.out"
MANIFEST = HERE / "results" / "06_batchB" / "manifest.csv"
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "06_batchB"))     # OUT_DIR only for tests
RY = 13.605693123                 # eV per Ry (CODATA 2018)
BOHR = 0.529177210903
TOL_E, TOL_F = 0.25, 0.25         # eV, eV/A (decision rule above)
# --------------------------------------------------------------------------


def last_energy_ry(path):
    t = path.read_text(errors="replace")
    assert "JOB DONE" in t, f"{path} not finished"
    return float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])


def forces_ev_a(path, n):
    t = path.read_text(errors="replace")
    f = re.findall(r"force =\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", t)
    assert len(f) >= n, f"{path}: {len(f)} force lines"
    return np.array(f[-n:], float) * RY / BOHR


OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(MANIFEST)))
try:
    e_clean = last_energy_ry(REF / "relax_top" / "relax_clean" / "pw.out") * RY
    e_gas = last_energy_ry(REF / "relax_bridge" / "relax_gas" / "pw.out") * RY
except (FileNotFoundError, AssertionError) as err:
    raise SystemExit(f"PBE references of Batch A not available: {err}")
print(f"references (PBE relaxed): clean slab {e_clean:.6f} eV, C2H2 {e_gas:.6f} eV")

res, table = [], []
for r in rows:
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists() or "JOB DONE" not in f.read_text(errors="replace"):
        print(f"{r['calc_dir']:<12s} not finished or not fetched yet")
        continue
    e_ry = last_energy_ry(f)
    e_ads = e_ry * RY - e_clean - e_gas
    fo = forces_ev_a(f, 40)
    fmax = float(np.abs(fo).max())
    frms = float(np.sqrt((fo ** 2).mean()))
    f_c = float(np.sqrt((fo[-4:-2] ** 2).mean()))
    err = float(r["E_ads_model_eV"]) - e_ads
    verdict = "minimum confirmed" if (abs(err) <= TOL_E and fmax <= TOL_F) else ("spurious" if err < -TOL_E else "unclear")
    table.append(dict(job=r["job"], calc=r["calc_dir"], model=r["model"], site=r["site"], site_kept=r["site_kept"],
                      n_au_contact=r["n_au_contact"], E_ads_model_eV=float(r["E_ads_model_eV"]),
                      E_ads_PBE_at_model_geometry_eV=round(e_ads, 4), error_model_minus_PBE_eV=round(err, 4),
                      PBE_force_max_component_eV_A=round(fmax, 3), PBE_force_rms_eV_A=round(frms, 3),
                      PBE_force_rms_on_C_eV_A=round(f_c, 3), verdict=verdict, E_total_Ry=e_ry))
    print(f"{r['calc_dir']:<12s} model {float(r['E_ads_model_eV']):>7.3f}  PBE {e_ads:>7.3f}  error {err:>7.3f} eV   "
          f"PBE forces: max {fmax:.3f}, rms {frms:.3f}, rms on C {f_c:.3f} eV/A   -> {verdict}")

if table:
    with open(OUT / "pbe_at_model_minima.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    summary = dict(n_done=len(table), n_expected=len(rows), rule=dict(tol_E_eV=TOL_E, tol_F_eV_A=TOL_F),
                   verdicts={t["calc"]: t["verdict"] for t in table})
    # reproducibility: MP-0 top against the test cell (same geometry, same settings)
    top = [t for t in table if t["calc"] == "mp0_top"]
    if top and TEST_CELL.exists() and "JOB DONE" in TEST_CELL.read_text(errors="replace"):
        d = (top[0]["E_total_Ry"] - last_energy_ry(TEST_CELL)) * RY * 1000
        summary["mp0_top_vs_test_cell_meV"] = round(d, 3)
        print(f"\nMP-0 top: total energy against the test cell run at the same geometry: {d:+.3f} meV")
    json.dump(summary, open(OUT / "batchB_summary.json", "w"), indent=1)
    print(f"\n{len(table)} of {len(rows)} points; wrote {OUT}")
else:
    print("\nno finished single point yet")
