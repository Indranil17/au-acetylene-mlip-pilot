# %% 27  Au(211) + C2H2: PBE relaxations of s211_1, s211_2, s211_5, s211_6 (r26b23 to r26b26) against the Batch G single points and the models
# Implements, without change, the RULES AND GATES written in the header of 26_stage_batch_j.py on 3 Dec 2026 before any output existed:
#  G1 first energy of each relaxation = PBE part of the Batch G single point within 1 meV; G2 'bfgs converged', largest free-atom force
#  <= 25.7 meV/A, the 18 fixed Au unmoved (otherwise PROVISIONAL and left out of R1 to R4); R1 MH-1 omat_pbe own minimum against the
#  PBE-relaxed E_ads (agrees <= 0.10, overbinds <= -0.25, underbinds >= +0.25, else intermediate; verdict "survives" if all converged
#  structures agree); R2 the four models at the PBE-relaxed geometries; R3 structure retention (adsorbate rms <= 0.30 A, closest C-Au change
#  <= 0.15 A, type unchanged; bonded < 2.8 A, physisorbed >= 3.0 A, else intermediate); R4 ordering (pairs with PBE difference > 0.05 eV);
#  R5 PBE+D3 with D3 not relaxed (torch-dftd BJ, PBE, no three-body); conjecture: gain in [-0.12, -0.03] eV, "analogy does not hold" below
#  -0.15 or above -0.01 eV. References: clean Au(211) = r26b22 (converged), gas = Batch A PBE gas.
# Reads FETCH_ROOT/{b23..b26}/s211_N_r/pw.out (default qe_outputs/r26y_fetch9); writes OUT_DIR (default results/13_batchJ).
# Runs as `python scripts/27_compare_batch_j.py`. Not checked independently until check_batch_j.py agrees.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np
from ase.io import read

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch9"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "13_batchJ"))
SP_FETCH = Path(os.environ.get("SP_FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch6"))
CLEAN_PW = Path(os.environ.get("CLEAN_PW", HERE / "qe_outputs" / "r26y_fetch8" / "b22" / "c211_clean_c" / "pw.out"))
MANIFEST = HERE / "results" / "06_batchB" / "manifest_au211_relax_b23b26.csv"
A = HERE / "qe_outputs" / "batchA_fetch3"
MH1 = HERE / "results" / "11_au211" / "mh1_omat_pbe_au211_structures.csv"
RY = 13.605693123
TOL_G1_MEV, F_THR, ORDER_EV, RMS_MAX, DCAU_MAX = 1.0, 25.7, 0.05, 0.30, 0.15
BAND = (-0.12, -0.03)
OUTER = (-0.15, -0.01)
CACHE = Path.home() / ".cache" / "mace"
MODELS = {"mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None), "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
          "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"), "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe")}
SP_SRC = {"s211_1": ("Au211_terrace_top_perp", "MP0_start"), "s211_2": ("Au211_terrace_top_para", "MP0_start"),
          "s211_5": ("Au211_edge_terrace_bridge_para", "builder_start"), "s211_6": ("Au211_edge_bridge_acrossedge", "MP0_start")}
# --------------------------------------------------------------------------


def bangs(t):
    return [float(x) * RY for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)]


def d3s(t):
    return [float(x) * RY for x in re.findall(r"DFT-D3 Dispersion\s+=\s+(-?\d+\.\d+)\s+Ry", t)]


def rule_a(e):
    return "agrees" if abs(e) <= 0.10 else ("overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate"))


def closest_c_au(at):
    s = np.array(at.get_chemical_symbols())
    au, c = np.where(s == "Au")[0], np.where(s == "C")[0]
    return float(min(at.get_distances(i, au, mic=True).min() for i in c))


def kind(d):
    return "bonded" if d < 2.8 else ("physisorbed" if d >= 3.0 else "intermediate")


def conj(g):
    return "as conjectured" if BAND[0] <= g <= BAND[1] else ("outside the band, inside the margin" if OUTER[0] <= g <= OUTER[1] else "analogy does not hold")


OUT.mkdir(parents=True, exist_ok=True)
man = list(csv.DictReader(open(MANIFEST)))
t22 = CLEAN_PW.read_text(errors="replace")
assert "bfgs converged" in t22 and "JOB DONE" in t22, "the clean reference r26b22 is not a converged finished output"
e_clean = bangs(t22)[-1]
clean_at = read(CLEAN_PW, format="espresso-out", index=-1)
gas_pw = A / "relax_bridge/relax_gas/pw.out"
e_gas = bangs(gas_pw.read_text(errors="replace"))[-1]
gas_at = read(gas_pw, format="espresso-out", index=-1)
mh1_rows = {(r["label"], r["source"]): r for r in csv.DictReader(open(MH1))}
res, summary = [], {}
for r in man:
    n = r["calc_dir"].replace("_r", "")
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists():
        print(f"{n}: no pw.out fetched yet")
        continue
    t = f.read_text(errors="replace")
    en = bangs(t)
    done, conv = "JOB DONE" in t, ("bfgs converged" in t) or ("End of BFGS" in t)
    sp_t = (SP_FETCH / r["sp_job"] / r["sp_dir"] / "pw.out").read_text(errors="replace")
    pbe_sp = bangs(sp_t)[-1] - d3s(sp_t)[-1]
    row = dict(calc=n, job=r["job"], energies=len(en), finished=done, bfgs_converged=conv)
    if not en:
        print(f"{n}: no energy yet")
        continue
    g1 = (en[0] - pbe_sp) * 1000
    row["G1_first_minus_single_point_meV"] = round(g1, 4)
    try:
        at0, at1 = read(f, format="espresso-out", index=0), read(f, format="espresso-out", index=-1)
        z = at0.positions[:, 2]
        fixed = sorted(np.argsort(z[:36])[:18].tolist())
        free = [i for i in range(len(at1)) if i not in fixed]
        fmax = float(np.abs(at1.get_forces()[free]).max() * 1000)
        mv = float(np.abs(at1.positions[fixed] - at0.positions[fixed]).max())
    except Exception as ex:                      # a truncated output (time limit stop) may not parse to the last image
        print(f"{n}: geometry/forces could not be read ({type(ex).__name__}); provisional only")
        at0 = at1 = None
        fmax, mv = float("nan"), float("nan")
    row.update(fmax_meV_per_A=round(fmax, 1), fixed_moved_A=mv)
    g2 = bool(done and conv and at1 is not None and fmax <= F_THR and mv < 1e-4)
    row["G1_pass"], row["G2_converged"] = abs(g1) <= TOL_G1_MEV, g2
    e_sp = pbe_sp - e_clean - e_gas
    e_rel = en[-1] - e_clean - e_gas
    row.update(E_ads_PBE_single_point_eV=round(e_sp, 4), E_ads_PBE_last_eV=round(e_rel, 4), gain_eV=round(e_rel - e_sp, 4), gain_vs_conjecture=conj(e_rel - e_sp))
    print(f"{n}: {len(en)} energies, finished={done}, converged={conv}, free-atom force {fmax:.1f} meV/A; G1 {g1:+.4f} meV ({'ok' if abs(g1) <= TOL_G1_MEV else 'FAIL'}); G2 {'ok' if g2 else 'NOT ok -> PROVISIONAL'}")
    print(f"   E_ads(PBE) single point {e_sp:+.4f} -> {'relaxed' if g2 else 'last (PROVISIONAL)'} {e_rel:+.4f} eV, gain {e_rel - e_sp:+.4f} eV ({conj(e_rel - e_sp)})")
    if at1 is not None:
        d0, d1 = closest_c_au(at0), closest_c_au(at1)
        rms = float(np.sqrt(((at1.positions[-4:] - at0.positions[-4:]) ** 2).sum(axis=1).mean()))
        retained = rms <= RMS_MAX and abs(d1 - d0) <= DCAU_MAX and kind(d0) == kind(d1)
        row.update(closest_C_Au_before_A=round(d0, 3), closest_C_Au_after_A=round(d1, 3), type_before=kind(d0), type_after=kind(d1), adsorbate_rms_A=round(rms, 3),
                   R3=("the same minimum" if retained else "different structure"))
        print(f"   R3: closest C-Au {d0:.3f} -> {d1:.3f} A ({kind(d0)} -> {kind(d1)}), adsorbate rms displacement {rms:.3f} A -> {row['R3']}")
    mh = float(mh1_rows[SP_SRC[n]]["E_ads_MH1_omat_pbe_eV"])
    row["E_ads_MH1_own_eV"] = mh
    row["R1_error_eV"] = round(mh - e_rel, 4)
    row["R1_reading"] = rule_a(mh - e_rel)
    res.append((row, at1, g2))
    print(f"   R1: MH-1 own {mh:+.3f} minus PBE {e_rel:+.3f} = {mh - e_rel:+.3f} eV -> {rule_a(mh - e_rel)}{'' if (g2 and abs(g1) <= TOL_G1_MEV) else '  (not counted: PROVISIONAL or G1 failed)'}")

ok = [(row, at1) for row, at1, g2 in res if g2 and row["G1_pass"]]
bad_g1 = [row["calc"] for row, at1, g2 in res if not row["G1_pass"]]
if bad_g1:
    print(f"G1 FAILED for {bad_g1}: those structures are not interpreted until the cause is found")
summary["structures"] = {row["calc"]: {k: v for k, v in row.items() if k != "calc"} for row, _, _ in res}
summary["n_started"], summary["n_converged_and_G1"] = len(res), len(ok)
if ok:
    import torch
    from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
    from mace.calculators import MACECalculator

    d3calc = TorchDFTD3Calculator(device="cpu", damping="bj", xc="pbe", dtype=torch.float64, abc=False)

    def d3_local(at):
        b = at.copy()
        b.pbc = True
        b.calc = d3calc
        return b.get_potential_energy()

    d3c, d3g = d3_local(clean_at), d3_local(gas_at)
    names = [row["calc"] for row, _ in ok]
    pbe = {row["calc"]: row["E_ads_PBE_last_eV"] for row, _ in ok}
    for row, at1 in ok:                                           # R5
        row["dD3_eV"] = round(d3_local(at1) - d3c - d3g, 4)
        row["E_ads_PBE_D3_not_relaxed_eV"] = round(row["E_ads_PBE_last_eV"] + row["dD3_eV"], 4)
        print(f"R5 {row['calc']}: dD3 {row['dD3_eV']:+.4f} eV, E_ads(PBE+D3, D3 not relaxed) {row['E_ads_PBE_D3_not_relaxed_eV']:+.4f} eV")
    verdict_bad = [row["calc"] for row, _ in ok if row["R1_reading"] != "agrees"]
    summary["R1_verdict"] = "survives" if not verdict_bad else f"does not survive for {len(verdict_bad)} of {len(ok)}: {verdict_bad}"
    print(f"R1 verdict: MH-1 omat_pbe agreement {summary['R1_verdict']}")
    model_rows, order = [], {}
    pairs = [(x, y) for i, x in enumerate(names) for y in names[i + 1:] if abs(pbe[x] - pbe[y]) > ORDER_EV]
    mh_col = {row["calc"]: row["E_ads_MH1_own_eV"] for row, _ in ok}
    wrong_own = [(x, y) for x, y in pairs if np.sign(mh_col[x] - mh_col[y]) != np.sign(pbe[x] - pbe[y])]
    order["mh1_omat_pbe_own_minimum"] = dict(pairs_tested=len(pairs), pairs_ordered_wrongly=len(wrong_own))
    for m, (p, h) in MODELS.items():
        calc = MACECalculator(model_paths=str(p), device="cpu", default_dtype="float64", **({"head": h} if h else {}))

        def et(at):
            b = at.copy()
            b.calc = calc
            return b.get_potential_energy()

        ec, eg = et(clean_at), et(gas_at)
        ea = {row["calc"]: et(at1) - ec - eg for row, at1 in ok}
        for k in names:
            model_rows.append(dict(model=m, calc=k, E_ads_model_eV=round(ea[k], 4), E_ads_PBE_relaxed_eV=pbe[k], error_eV=round(ea[k] - pbe[k], 4), reading=rule_a(ea[k] - pbe[k])))
        wrong = [(x, y) for x, y in pairs if np.sign(ea[x] - ea[y]) != np.sign(pbe[x] - pbe[y])]
        order[m] = dict(pairs_tested=len(pairs), pairs_ordered_wrongly=len(wrong), mean_error_eV=round(float(np.mean([ea[k] - pbe[k] for k in names])), 4))
        print(f"R2/R4 {m:<13s} errors " + " ".join(f"{k} {ea[k] - pbe[k]:+.3f}" for k in names) + f"; mean {order[m]['mean_error_eV']:+.3f}; ordering {len(wrong)} of {len(pairs)} pairs wrong")
    print(f"R4 MH-1 omat_pbe own-minimum column: {len(wrong_own)} of {len(pairs)} pairs wrong")
    summary["ordering"] = order
    with open(OUT / "models_at_PBE_relaxed_geometries.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(model_rows[0]))
        w.writeheader()
        w.writerows(model_rows)
else:
    print("no structure is converged with G1 passed: no R1 verdict, no model comparison")
if res:
    keys = []
    for row, _, _ in res:
        keys += [k for k in row if k not in keys]
    with open(OUT / "au211_relaxed.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows([row for row, _, _ in res])
json.dump(summary, open(OUT / "batchJ_summary.json", "w"), indent=1, default=str)
print("wrote", OUT)
