# %% 05  Compare the QE (PBE) test cell with the four MACE models, same geometries
# Reads the fetched pw.out files in qe_outputs/test_cell_v2/. Geometry: the MP-0 relaxed
# Au(111) + C2H2 (top, para), the clean slab and C2H2 alone (results/01_relax/mp0_medium), the
# same atoms that were written to the pw.in files (shifted rigidly in z only, no effect).
# Metrics, as fixed before any DFT number was seen (README.md, pre-set metrics):
#   1. force RMSE of each model against PBE on this one adsorbed slab: Au, C, H, all atoms,
#      per force component (3N values). Flag at 100 meV/A.
#   2. E_ads at these fixed geometries, model against PBE. Flag at 0.10 eV.
#   plus the convergence of PBE with cutoff (50/400 -> 60/480 Ry) and with k points (4x4x1 -> 6x6x1).
# One site, one geometry: this is a test of the setup and a first look, not a result about
# site ranking. No dispersion on either side. Runs as one Jupyter cell or as `python scripts/05_compare_test_cell.py`.

from pathlib import Path
import json
import re

import numpy as np
from ase.io import read

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CACHE = Path.home() / ".cache" / "mace"
MODELS = {
    "mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None),
    "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"),
    "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe"),
    "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
}
DFT = HERE / "qe_outputs" / "test_cell_v2"
GEOM = HERE / "results" / "01_relax" / "mp0_medium" / "relaxed.extxyz"
LABELS = dict(ads="Au111_top_para", clean="Au111_clean", gas="C2H2_gas")
OUT = HERE / "results" / "04_dft_test"
RY = 13.605693123            # eV per Ry
RYBOHR = RY / 0.529177210903  # eV/A per Ry/bohr
FLAG_FORCE, FLAG_EADS = 0.100, 0.10
# --------------------------------------------------------------------------


def parse(pw_out):
    """(F in eV from the '!' line, forces in eV/A as (N,3) array, wall seconds, iterations) or None."""
    f = DFT / pw_out
    if not f.exists():
        return None
    t = f.read_text()
    m = re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)
    if not m:
        return None
    forces = None
    blk = re.search(r"Forces acting on atoms \(cartesian axes, Ry/au\):\s*\n\s*\n((?:\s+atom\s+\d+\s+type\s+\d+\s+force =.*\n)+)", t)
    if blk:
        forces = np.array([[float(x) for x in l.split("=")[1].split()] for l in blk.group(1).strip().splitlines()]) * RYBOHR
    wall = re.findall(r"PWSCF\s*:.*?([\d.]+)s WALL", t)
    wall_s = None
    if wall:
        wall_s = float(wall[-1])
    mm = re.search(r"PWSCF\s*:\s*(?:(\d+)h)?\s*(?:(\d+)m)?\s*([\d.]+)s CPU\s+(?:(\d+)h)?\s*(?:(\d+)m)?\s*([\d.]+)s WALL", t)
    if mm:
        wall_s = int(mm.group(4) or 0) * 3600 + int(mm.group(5) or 0) * 60 + float(mm.group(6))
    it = re.findall(r"convergence has been achieved in\s+(\d+) iterations", t)
    return dict(E_eV=float(m[-1]) * RY, forces=forces, wall_s=wall_s, iterations=int(it[-1]) if it else None)


calcs = {name: parse(f"{name}/pw.out") for name in
         ["ads_e50_k4", "clean_e50_k4", "gas_e50", "ads_e60_k4", "clean_e60_k4", "gas_e60", "ads_e50_k6"]}
print("QE runs read:", {k: ("ok" if v else "MISSING") for k, v in calcs.items()})
OUT.mkdir(parents=True, exist_ok=True)
geom = {a.info["label"]: a for a in read(GEOM, index=":")}
res = dict(timing={k: dict(wall_s=v["wall_s"], iterations=v["iterations"]) for k, v in calcs.items() if v})

# ---- PBE convergence ----
if all(calcs[k] for k in ("ads_e50_k4", "clean_e50_k4", "gas_e50")):
    res["E_ads_PBE_e50_eV"] = calcs["ads_e50_k4"]["E_eV"] - calcs["clean_e50_k4"]["E_eV"] - calcs["gas_e50"]["E_eV"]
if all(calcs[k] for k in ("ads_e60_k4", "clean_e60_k4", "gas_e60")):
    res["E_ads_PBE_e60_eV"] = calcs["ads_e60_k4"]["E_eV"] - calcs["clean_e60_k4"]["E_eV"] - calcs["gas_e60"]["E_eV"]
if "E_ads_PBE_e50_eV" in res and "E_ads_PBE_e60_eV" in res:
    res["dE_ads_cutoff_eV"] = res["E_ads_PBE_e60_eV"] - res["E_ads_PBE_e50_eV"]
if calcs["ads_e50_k4"] and calcs["ads_e60_k4"] and calcs["ads_e50_k4"]["forces"] is not None and calcs["ads_e60_k4"]["forces"] is not None:
    d = calcs["ads_e60_k4"]["forces"] - calcs["ads_e50_k4"]["forces"]
    res["force_change_cutoff_rmse_meV_per_A"] = float(np.sqrt((d ** 2).mean()) * 1000)
    res["force_change_cutoff_max_meV_per_A"] = float(np.abs(d).max() * 1000)
if calcs["ads_e50_k4"] and calcs["ads_e50_k6"]:
    res["dE_total_k6_minus_k4_eV"] = calcs["ads_e50_k6"]["E_eV"] - calcs["ads_e50_k4"]["E_eV"]
    if calcs["ads_e50_k4"]["forces"] is not None and calcs["ads_e50_k6"]["forces"] is not None:
        d = calcs["ads_e50_k6"]["forces"] - calcs["ads_e50_k4"]["forces"]
        res["force_change_k_rmse_meV_per_A"] = float(np.sqrt((d ** 2).mean()) * 1000)

# ---- model against PBE (50/400 Ry, 4x4x1) ----
from mace.calculators import MACECalculator
ads, clean, gas = (geom[LABELS[k]] for k in ("ads", "clean", "gas"))
sym = np.array(ads.get_chemical_symbols())
res["models"] = {}
dft_f = calcs["ads_e50_k4"]["forces"] if calcs["ads_e50_k4"] else None
for name, (path, head) in MODELS.items():
    kw = {"head": head} if head else {}
    calc = MACECalculator(model_paths=str(path), device="cpu", default_dtype="float64", **kw)
    e = {}
    for key, a in (("ads", ads), ("clean", clean), ("gas", gas)):
        b = a.copy()
        b.calc = calc
        e[key] = b.get_potential_energy()
        if key == "ads":
            fm = b.get_forces()
    row = dict(E_ads_at_MP0_geometry_eV=e["ads"] - e["clean"] - e["gas"])
    if "E_ads_PBE_e50_eV" in res:
        row["E_ads_error_vs_PBE_eV"] = row["E_ads_at_MP0_geometry_eV"] - res["E_ads_PBE_e50_eV"]
    if dft_f is not None:
        d = fm - dft_f
        row["force_rmse_all_meV_per_A"] = float(np.sqrt((d ** 2).mean()) * 1000)
        for el in ("Au", "C", "H"):
            s = sym == el
            row[f"force_rmse_{el}_meV_per_A"] = float(np.sqrt((d[s] ** 2).mean()) * 1000)
        row["force_rms_dft_all_meV_per_A"] = float(np.sqrt((dft_f ** 2).mean()) * 1000)
    res["models"][name] = row

(OUT / "test_cell_comparison.json").write_text(json.dumps(res, indent=1))

# ---- print ----
print("\nSCF timing (16 cores):")
for k, v in res["timing"].items():
    print(f"  {k:<14s} {v['wall_s']:8.1f} s wall  {v['iterations']} iterations")
print("\nPBE convergence (Quantum ESPRESSO, PAW):")
for k in ("E_ads_PBE_e50_eV", "E_ads_PBE_e60_eV", "dE_ads_cutoff_eV", "force_change_cutoff_rmse_meV_per_A",
          "force_change_cutoff_max_meV_per_A", "dE_total_k6_minus_k4_eV", "force_change_k_rmse_meV_per_A"):
    if k in res:
        print(f"  {k:<40s} {res[k]:10.4f}")
print(f"\nModel against PBE at the MP-0 relaxed geometry, Au(111) top (para). Flags: force {FLAG_FORCE*1000:.0f} meV/A, E_ads {FLAG_EADS:.2f} eV")
print(f"  {'model':<14s} {'E_ads(eV)':>10s} {'error(eV)':>10s} {'F rmse all':>11s} {'Au':>7s} {'C':>7s} {'H':>7s}   (meV/A per component)")
for name, r in res["models"].items():
    flag = ""
    if abs(r.get("E_ads_error_vs_PBE_eV", 0)) > FLAG_EADS:
        flag += " E_ads<--"
    if r.get("force_rmse_all_meV_per_A", 0) > FLAG_FORCE * 1000:
        flag += " F<--"
    print(f"  {name:<14s} {r['E_ads_at_MP0_geometry_eV']:10.3f} {r.get('E_ads_error_vs_PBE_eV', float('nan')):10.3f} "
          f"{r.get('force_rmse_all_meV_per_A', float('nan')):11.1f} {r.get('force_rmse_Au_meV_per_A', float('nan')):7.1f} "
          f"{r.get('force_rmse_C_meV_per_A', float('nan')):7.1f} {r.get('force_rmse_H_meV_per_A', float('nan')):7.1f}{flag}")
if "E_ads_PBE_e50_eV" in res:
    print(f"\nPBE E_ads at this geometry (50/400 Ry, 4x4x1): {res['E_ads_PBE_e50_eV']:.3f} eV (no dispersion, not relaxed)")
print(f"wrote {OUT / 'test_cell_comparison.json'}")
