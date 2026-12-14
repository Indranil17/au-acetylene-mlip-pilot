# %% 20  Au(211) + C2H2: PBE at the MH-1 structures, the PBE bulk lattice constant, and the four models at the same geometries
# Reads qe_outputs/r26y_fetch6/{b16,b17,b18}/<calc>/pw.out (raw copy of the r26y results). Parts:
#  1. BULK: PBE energy of fcc Au at seven lattice constants (50/400 Ry, MV 0.01 Ry, k 14x14x14), fitted with a quadratic through
#     the five points nearest the minimum -> a0(PBE). Rule: "assumption supported" if |a0 - 4.16 A| <= 0.02 A (4.16 A is the lattice
#     constant of every slab so far), otherwise "assumption not supported" and every E_ads of this pilot carries that condition.
#  2. CLEAN Au(211): the PBE relaxation must have converged ('bfgs converged', largest free-atom force component <= 25.7 meV/A).
#  3. SINGLE POINTS s211_1..8 (PBE+D3 in QE; the PBE part is the total minus QE's printed D3 term):
#       E_ads(PBE)    = E(slab + C2H2, PBE part) - E(clean Au(211), PBE relaxed) - E(gas, PBE relaxed, Batch A)
#       E_ads(PBE+D3) = E_ads(PBE) + dD3, dD3 = D3(slab + C2H2, QE) - D3(clean, torch-dftd at the PBE-relaxed clean geometry) - D3(gas, QE Batch D)
#     GATES (fixed on 2 Dec 2026 before any output existed): (G-D3) QE's D3 of each single point equals torch-dftd (BJ, PBE, no three-body)
#     at the same geometry within 1 meV in absolute energy; (G-clean) the clean relaxation converged.
#     READING for MH-1 omat_pbe at its own structure: error = E_ads(MH-1, own structure, from 18_au211_mh1_starts.py) - E_ads(PBE at
#     that geometry): "agrees" |error| <= 0.10 eV, "overbinds" error <= -0.25 eV, "underbinds" error >= +0.25 eV, otherwise "intermediate".
#     A PBE E_ads at a MH-1 geometry is not a PBE minimum; it says how MH-1's own structures look in PBE.
#  4. THE FOUR MODELS at the same eight geometries (model energies of slab + C2H2, of the PBE-relaxed clean Au(211) and of the PBE gas):
#     error = model - PBE, same words. ORDERING among the eight geometries: pairs whose PBE E_ads differ by more than 0.05 eV; a pair
#     is ordered wrongly if the model's difference has the opposite sign; counts per model.
# Runs as `python scripts/20_compare_batch_g.py`. Not checked independently until check_batch_g.py agrees.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np
from ase.io import read

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch6"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "12_batchG"))
# Added on 3 Dec 2026 (before any output of b22 existed; NO rule below changed): CLEAN_PW, if set, is a pw.out used in place of
# r26b16's c211_clean/pw.out as the clean Au(211) reference, e.g. the continuation b22 (see 25_stage_batch_i.py). The gates and
# readings apply to it unchanged (BFGS converged and largest free-atom force <= 25.7 meV/A).
CLEAN_PW = os.environ.get("CLEAN_PW")
MANIFEST = HERE / "results" / "06_batchB" / "manifest_au211_b16b18.csv"
A = HERE / "qe_outputs" / "batchA_fetch3"
D4 = HERE / "qe_outputs" / "r26y_fetch4"
MH1 = HERE / "results" / "11_au211" / "mh1_omat_pbe_au211_structures.csv"
RY = 13.605693123
A_SLAB, TOL_A, TOL_D3_MEV, F_THR, ORDER_EV = 4.16, 0.02, 1.0, 25.7, 0.05
CACHE = Path.home() / ".cache" / "mace"
MODELS = {"mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None), "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
          "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"), "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe")}
SP_SRC = {"s211_1": ("Au211_terrace_top_perp", "MP0_start"), "s211_2": ("Au211_terrace_top_para", "MP0_start"),
          "s211_3": ("Au211_edge_top_alongedge", "builder_start"), "s211_4": ("Au211_edge_top_acrossedge", "builder_start"),
          "s211_5": ("Au211_edge_terrace_bridge_para", "builder_start"), "s211_6": ("Au211_edge_bridge_acrossedge", "MP0_start"),
          "s211_7": ("Au211_terrace_top_para", "builder_start"), "s211_8": ("Au211_edge_bridge_alongedge", "builder_start")}
# --------------------------------------------------------------------------


def bangs(t):
    return [float(x) * RY for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)]


def d3s(t):
    return [float(x) * RY for x in re.findall(r"DFT-D3 Dispersion\s+=\s+(-?\d+\.\d+)\s+Ry", t)]


def rule_a(e):
    return "agrees" if abs(e) <= 0.10 else ("overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate"))


OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(MANIFEST)))
text = {}
for r in rows:
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if CLEAN_PW and r["calc_dir"] == "c211_clean":
        f = Path(CLEAN_PW)
    if f.exists() and "JOB DONE" in f.read_text(errors="replace"):
        text[r["calc_dir"]] = (f, f.read_text(errors="replace"))
    else:
        print(f"{r['calc_dir']:<12s} not finished or not fetched yet")
summary = {}

# ---- 1 bulk
bulk = {float(n.replace("bulk_a", "")): bangs(t[1])[-1] for n, t in text.items() if n.startswith("bulk_a")}
if len(bulk) == 7:
    a = np.array(sorted(bulk))
    e = np.array([bulk[x] for x in a])
    i0 = int(np.argmin(e))
    sel = slice(max(0, i0 - 2), min(7, i0 + 3))
    c = np.polyfit(a[sel], e[sel], 2)
    a0 = -c[1] / (2 * c[0])
    ok = abs(a0 - A_SLAB) <= TOL_A
    summary["bulk"] = dict(a0_PBE_A=round(float(a0), 4), assumed_A=A_SLAB, reading="assumption supported" if ok else "assumption not supported",
                           energies_eV={f"{x:.2f}": round(float(bulk[x]), 6) for x in a})
    print(f"1 bulk Au PBE: a0 = {a0:.4f} A (quadratic through {len(a[sel])} points); slabs use {A_SLAB} A -> {summary['bulk']['reading']}")
else:
    print(f"1 bulk: {len(bulk)} of 7 runs finished")

# ---- 2 clean slab
clean_ok = False
if "c211_clean" in text:
    f, t = text["c211_clean"]
    conv = ("bfgs converged" in t) or ("End of BFGS" in t)
    at = read(f, format="espresso-out", index=-1)
    z = at.positions[:, 2]
    fixed = sorted(range(len(at)), key=lambda i: z[i])[:18]
    free = [i for i in range(len(at)) if i not in fixed]
    fmax = float(np.abs(at.get_forces()[free]).max() * 1000)
    clean_ok = conv and fmax <= F_THR
    e_clean = bangs(t)[-1]
    print(f"2 clean Au(211): converged={conv}, {len(bangs(t))} energies, free-atom force {fmax:.1f} meV/A -> {'ok' if clean_ok else 'NOT ok'}")
    summary["clean"] = dict(converged=conv, steps=len(bangs(t)), fmax_meV_per_A=round(fmax, 1))

# ---- 3 single points
table = []
if clean_ok:
    import torch
    from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

    d3calc = TorchDFTD3Calculator(device="cpu", damping="bj", xc="pbe", dtype=torch.float64, abc=False)

    def d3_local(at):
        b = at.copy()
        b.pbc = True
        b.calc = d3calc
        return b.get_potential_energy()

    gas_txt = (A / "relax_bridge/relax_gas/pw.out").read_text(errors="replace")
    e_gas = bangs(gas_txt)[-1]
    gas_d3_txt = (D4 / "b8/gas/pw.out").read_text(errors="replace")
    d3_gas = d3s(gas_d3_txt)[-1]
    d3_clean = d3_local(read(text["c211_clean"][0], format="espresso-out", index=-1))
    mh1_rows = {(r["label"], r["source"]): r for r in csv.DictReader(open(MH1))}
    gate_d3 = True
    for n in sorted(k for k in text if k.startswith("s211_")):
        f, t = text[n]
        tot, d3q = bangs(t)[-1], d3s(t)[-1]
        at = read(f, format="espresso-out", index=-1)
        gap = 1000 * (d3q - d3_local(at))
        gate_d3 &= abs(gap) <= TOL_D3_MEV
        e_pbe = (tot - d3q) - e_clean - e_gas
        dd3 = d3q - d3_clean - d3_gas
        lab, src = SP_SRC[n]
        mh = float(mh1_rows[(lab, src)]["E_ads_MH1_omat_pbe_eV"])
        err = mh - e_pbe
        table.append(dict(calc=n, structure=f"{lab} {src}", E_ads_PBE_eV=round(e_pbe, 4), dD3_eV=round(dd3, 4), E_ads_PBE_D3_eV=round(e_pbe + dd3, 4),
                          E_ads_MH1_own_eV=mh, MH1_minus_PBE_eV=round(err, 4), reading=rule_a(err), D3_QE_minus_local_meV=round(gap, 3),
                          closest_C_Au_A=mh1_rows[(lab, src)]["closest_C_Au_A"], MH1_type=mh1_rows[(lab, src)]["type"]))
        print(f"3 {n} {lab:<32s} {src:<13s} MH-1 {mh:+.3f}  PBE {e_pbe:+.3f}  error {err:+.3f} -> {rule_a(err)}   PBE+D3 {e_pbe + dd3:+.3f}   D3 gap {gap:+.3f} meV")
    summary["gate_D3_QE_vs_local"] = bool(gate_d3)
    print(f"gate D3 (QE against torch-dftd, <= {TOL_D3_MEV} meV absolute): {gate_d3}")
    if table:
        with open(OUT / "au211_single_points.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(table[0]))
            w.writeheader()
            w.writerows(table)

    # ---- 4 four models at the eight geometries
    if len(table) == 8:
        from mace.calculators import MACECalculator
        clean_at = read(text["c211_clean"][0], format="espresso-out", index=-1)
        gas_at = read(A / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1)
        geos = {n: read(text[n][0], format="espresso-out", index=-1) for n in SP_SRC}
        pbe = {r["calc"]: r["E_ads_PBE_eV"] for r in table}
        model_rows, order = [], {}
        names = sorted(SP_SRC)
        for m, (p, h) in MODELS.items():
            calc = MACECalculator(model_paths=str(p), device="cpu", default_dtype="float64", **({"head": h} if h else {}))

            def et(at):
                b = at.copy()
                b.calc = calc
                return b.get_potential_energy()

            ec, eg = et(clean_at), et(gas_at)
            ea = {n: et(geos[n]) - ec - eg for n in names}
            for n in names:
                err = ea[n] - pbe[n]
                model_rows.append(dict(model=m, calc=n, E_ads_model_eV=round(ea[n], 4), E_ads_PBE_eV=pbe[n], error_eV=round(err, 4), reading=rule_a(err)))
            pairs = [(x, y) for i, x in enumerate(names) for y in names[i + 1:] if abs(pbe[x] - pbe[y]) > ORDER_EV]
            wrong = [(x, y) for x, y in pairs if np.sign(ea[x] - ea[y]) != np.sign(pbe[x] - pbe[y])]
            order[m] = dict(pairs_tested=len(pairs), pairs_ordered_wrongly=len(wrong), mean_error_eV=round(float(np.mean([ea[n] - pbe[n] for n in names])), 4))
            print(f"4 {m:<13s} mean error {order[m]['mean_error_eV']:+.3f} eV; ordering: {len(wrong)} of {len(pairs)} pairs wrong (PBE difference > {ORDER_EV} eV)")
        with open(OUT / "au211_models_at_MH1_geometries.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(model_rows[0]))
            w.writeheader()
            w.writerows(model_rows)
        summary["ordering"] = order
else:
    print("clean Au(211) relaxation not finished: no E_ads")
summary["MH1_readings"] = {r["calc"]: r["reading"] for r in table}
json.dump(summary, open(OUT / "batchG_summary.json", "w"), indent=1)
print("wrote", OUT)
