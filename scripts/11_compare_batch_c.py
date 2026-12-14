# %% 11  PBE relaxations from the models' bonded geometries: where does PBE settle, and how deep?
# Reads qe_outputs/r26y_fetch3/{b5,b6,b7}/<calc>/pw.out (raw copy of the r26y results) and the PBE references of
# Batch A (relaxed clean slab and relaxed gas, qe_outputs/batchA_fetch3). Calculations: b5 MP-0 bridge start,
# b6 MP-0 hcp start, b7 MPA-0 bridge start. For each: start and final E_ads(PBE), BFGS status, closest C-Au distance,
# number of Au atoms within 2.8 A of a C atom, C-C distance, final largest free force component, comparison with the model's
# own-minimum E_ads and with the Batch A physisorbed PBE minimum of the same site type.
# READING RULES, fixed on 2 Dec 2026 before any of these outputs existed (do not change them after seeing the outputs):
#   "bonded in PBE"     : converged, closest C-Au < 2.8 A, and E_ads(final) <= E_ads(Batch A physisorbed minimum, same site) - 0.05 eV
#   "falls back"        : converged and closest C-Au >= 3.0 A (the Batch B energies were part of a path to the physisorbed state)
#   "not converged"     : no claim about a minimum; report steps and the energy trend only
#   anything else       : "unclear"
#   A site contrast is claimed only between two calculations that are both "bonded in PBE", and only if the two final
#   E_ads differ by more than 0.05 eV (the threshold of the ordering metric in README.md, pre-set metrics).
# Runs as one Jupyter cell or as `python scripts/11_compare_batch_c.py`. Not checked independently until check_batch_c.py agrees.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch3"))
REF = HERE / "qe_outputs" / "batchA_fetch3"
MANIFEST = HERE / "results" / "06_batchB" / "manifest_relax_b5b7.csv"
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "07_batchC"))      # OUT_DIR only for tests
ADS_CSV = HERE / "results" / "02_tables" / "adsorption_all.csv"
RY = 13.605693123
CONTACT, FALLBACK, MARGIN = 2.8, 3.0, 0.05
CALC_MAP = {"b5": "relax_bridge", "b6": "relax_hcp", "b7": "relax_bridge"}     # Batch A physisorbed reference site
SITE_OF = {"b5": "bridge", "b6": "hcp", "b7": "bridge"}
# --------------------------------------------------------------------------


def bang(txt):
    return [float(x) * RY for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", txt, re.M)]


def last_positions(txt, n=40):
    i = [m.start() for m in re.finditer(r"ATOMIC_POSITIONS \(angstrom\)", txt)][-1]
    rows = re.findall(r"^\s*(Au|C|H)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", txt[i:], re.M)[:n]
    assert len(rows) == n
    return [r[0] for r in rows], np.array([r[1:] for r in rows], float)


def cell_from_input(path):
    t = Path(path).read_text()
    m = re.search(r"CELL_PARAMETERS angstrom\s*\n\s*(\S+)\s+(\S+)\s+(\S+)\s*\n\s*(\S+)\s+(\S+)\s+(\S+)\s*\n\s*(\S+)\s+(\S+)\s+(\S+)", t)
    return np.array(m.groups(), float).reshape(3, 3)


def contacts(sym, pos, cell):
    """closest C-Au distance and number of Au within CONTACT of a C atom, lateral images -1..1."""
    au = np.array([p for s, p in zip(sym, pos) if s == "Au"])
    cs = np.array([p for s, p in zip(sym, pos) if s == "C"])
    best, near = 9.9, set()
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            shift = i * cell[0] + j * cell[1]
            d = np.linalg.norm((au + shift)[None, :, :] - cs[:, None, :], axis=2)
            best = min(best, d.min())
            near |= set(np.argwhere(d < CONTACT)[:, 1].tolist())
    return best, len(near)


OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(MANIFEST)))
try:
    ref_c, ref_g = bang((REF / "relax_top/relax_clean/pw.out").read_text())[-1], bang((REF / "relax_bridge/relax_gas/pw.out").read_text())[-1]
    phys = {}
    for s in ("bridge", "hcp"):
        t = (REF / f"relax_{s}/relax_{s}/pw.out").read_text()
        phys[s] = bang(t)[-1] - ref_c - ref_g
except FileNotFoundError as err:
    raise SystemExit(f"Batch A references not available: {err}")
print(f"Batch A physisorbed PBE minima: bridge {phys['bridge']:+.4f} eV, hcp {phys['hcp']:+.4f} eV")
ads = {(r["model"], r["label"]): r for r in csv.DictReader(open(ADS_CSV))}

table = []
for r in rows:
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists():
        print(f"{r['calc_dir']:<12s} not fetched yet")
        continue
    t = f.read_text(errors="replace")
    e = bang(t)
    if not e:
        print(f"{r['calc_dir']:<12s} no energy yet")
        continue
    converged = "bfgs converged" in t or "End of BFGS Geometry Optimization" in t
    finished = "JOB DONE" in t
    start_ads = e[0] - ref_c - ref_g
    final_ads = e[-1] - ref_c - ref_g
    sym, pos = last_positions(t)
    cell = cell_from_input(FETCH / r["job"] / r["calc_dir"] / "pw.in")
    d_cau, n_au = contacts(sym, pos, cell)
    cc = float(np.linalg.norm(pos[sym.index("C")] - pos[len(sym) - 1 - sym[::-1].index("C")]))
    forces = np.array(re.findall(r"force =\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", t)[-40:], float) * RY / 0.529177210903
    free = np.array([not ln.split()[-3:] == ["0", "0", "0"] for ln in
                     (FETCH / r["job"] / r["calc_dir"] / "pw.in").read_text().split("ATOMIC_POSITIONS angstrom")[1].split("K_POINTS")[0].strip().splitlines()])
    assert len(free) == 40 and int((~free).sum()) == 18
    fmax = float(np.abs(forces[free]).max())                 # free atoms only (fixed atoms carry forces that are not applied)
    site = SITE_OF[r["job"]]
    if converged and d_cau < CONTACT and final_ads <= phys[site] - MARGIN:
        reading = "bonded in PBE"
    elif converged and d_cau >= FALLBACK:
        reading = "falls back"
    elif not converged:
        reading = "not converged"
    else:
        reading = "unclear"
    model_e = float(ads[(r["model"], r["label"])]["E_ads_eV"])
    table.append(dict(job=r["job"], calc=r["calc_dir"], model=r["model"], bfgs_energies=len(e), converged=converged, finished=finished,
                      E_ads_start_eV=round(start_ads, 4), E_ads_PBE_final_eV=round(final_ads, 4),
                      E_ads_model_own_min_eV=model_e, model_minus_PBE_final_eV=round(model_e - final_ads, 4),
                      batchA_physisorbed_PBE_eV=round(phys[site], 4), closest_C_Au_A=round(d_cau, 3), n_au_within_2p8=n_au,
                      CC_A=round(cc, 3), fmax_eV_A=round(fmax, 3), reading=reading))
    print(f"{r['calc_dir']:<12s} {len(e):2d} energies  conv={converged!s:<5} start {start_ads:+.3f} -> final {final_ads:+.3f} eV "
          f"(Batch A physisorbed {phys[site]:+.3f}; model {model_e:+.3f})  C-Au {d_cau:.2f} A, {n_au} Au<2.8, C-C {cc:.3f} A, fmax {fmax:.3f} eV/A -> {reading}")

if table:
    with open(OUT / "pbe_relaxed_from_model_geometries.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    bonded = [t for t in table if t["reading"] == "bonded in PBE"]
    contrast = None
    if len(bonded) >= 2:
        e_ = [t["E_ads_PBE_final_eV"] for t in bonded]
        contrast = f"{max(e_) - min(e_):.3f} eV between the bonded calculations {[t['calc'] for t in bonded]} (claim only if > {MARGIN} eV)"
    json.dump(dict(n_done=len(table), readings={t["calc"]: t["reading"] for t in table}, site_contrast=contrast,
                   rule=dict(contact_A=CONTACT, fallback_A=FALLBACK, margin_eV=MARGIN)), open(OUT / "batchC_summary.json", "w"), indent=1)
    print(f"\nsite contrast among bonded results: {contrast}")
    print(f"{len(table)} of {len(rows)} calculations read; wrote {OUT}")
else:
    print("\nnothing to read yet")
