# %% 32  Au(211) + C2H2: the eight PBE-relaxed structures together (Batch J: s211_1, 2, 5, 6; Batch K: s211_3, 4, 7, 8).
# Implements, without change, the COMBINED-EIGHT rules written in the header of 28_stage_batch_k.py on 4 Dec 2026 before any b27 to b30 output:
#  Only structures that passed G1 and G2 (bfgs converged, largest free-atom force <= 25.7 meV/A, fixed Au unmoved) are used.
#  C1 R1 verdict over all converged of the eight: "survives" if all read "agrees" (MH-1 omat_pbe own minimum minus E_ads(PBE, relaxed): agrees
#     |error| <= 0.10 eV), else "does not survive for k of n" with the list.
#  C2 table of the eight gains and R3 outcomes (R3 "different structure" is marked; such a structure stays in C1 to C4 with the mark).
#  C3 ordering among the converged eight: pairs with an E_ads(PBE, relaxed) difference above 0.05 eV; a model's pair is wrong if its difference
#     has the opposite sign (energies at the PBE-relaxed geometries; for MH-1 omat_pbe also its own-minimum column); counts only.
#  C4 per model the signed mean error and range over the converged eight at the PBE geometries, with the reading words counted.
# Reads J_DIR (default results/13_batchJ) and K_DIR (default results/15_batchK); writes OUT_DIR (default results/17_au211_eight).
# Runs as `python scripts/32_combine_au211_eight.py`. Plain bookkeeping on the two compare scripts' tables, no new physics.

from pathlib import Path
import csv
import json
import os

import numpy as np

HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
J = Path(os.environ.get("J_DIR", HERE / "results" / "13_batchJ"))
K = Path(os.environ.get("K_DIR", HERE / "results" / "15_batchK"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "17_au211_eight"))
ORDER_EV = 0.05
MODELS = ["mp0_medium", "mpa0_medium", "mh1_omat_pbe", "mh1_oc20"]


def rule_a(e):
    return "agrees" if abs(e) <= 0.10 else ("overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate"))


OUT.mkdir(parents=True, exist_ok=True)
rows, models = [], []
for d in (J, K):
    rows += [dict(r, batch=d.name) for r in csv.DictReader(open(d / "au211_relaxed.csv"))]
    mp = d / "models_at_PBE_relaxed_geometries.csv"
    if mp.exists():
        models += list(csv.DictReader(open(mp)))
ok = [r for r in rows if r["G2_converged"] == "True" and r["G1_pass"] == "True"]
left_out = [r["calc"] for r in rows if r not in ok]
print(f"structures with a table row: {len(rows)}; passed G1 and G2: {len(ok)}; left out: {left_out}")
names = sorted(r["calc"] for r in ok)
pbe = {r["calc"]: float(r["E_ads_PBE_last_eV"]) for r in ok}
own = {r["calc"]: float(r["E_ads_MH1_own_eV"]) for r in ok}
# C1
bad = [r["calc"] for r in ok if r["R1_reading"] != "agrees"]
verdict = "survives" if not bad else f"does not survive for {len(bad)} of {len(ok)}: {bad}"
errs = {r["calc"]: float(r["R1_error_eV"]) for r in ok}
print(f"C1 R1 verdict over {len(ok)} converged: MH-1 omat_pbe agreement {verdict}; errors " + ", ".join(f"{k} {v:+.3f}" for k, v in sorted(errs.items())) + f"; largest |error| {max(abs(v) for v in errs.values()):.3f} eV")
# C2
print("C2 table (calc, E_ads single point -> relaxed, gain, C-Au before -> after, rms, R3, batch):")
for r in sorted(rows, key=lambda x: x["calc"]):
    print(f"   {r['calc']}: {r['E_ads_PBE_single_point_eV']} -> {r['E_ads_PBE_last_eV']}, gain {r['gain_eV']}, C-Au {r.get('closest_C_Au_before_A', '')} -> {r.get('closest_C_Au_after_A', '')}, rms {r.get('adsorbate_rms_A', '')}, {r.get('R3', '')}{'' if r in ok else '  (PROVISIONAL or G1 failed: not counted)'} [{r['batch']}]")
gains = [float(r["gain_eV"]) for r in ok]
print(f"   gains over the converged: min {min(gains):+.4f}, max {max(gains):+.4f}, mean {np.mean(gains):+.4f} eV")
diff_struct = [r["calc"] for r in ok if r.get("R3") != "the same minimum"]
print(f"   R3 'different structure' among the converged: {diff_struct if diff_struct else 'none'}")
# C3
pairs = [(x, y) for i, x in enumerate(names) for y in names[i + 1:] if abs(pbe[x] - pbe[y]) > ORDER_EV]
em = {(m["model"], m["calc"]): float(m["E_ads_model_eV"]) for m in models}
order = {"n_converged": len(names), "pairs_tested": len(pairs)}
wrong_own = [(x, y) for x, y in pairs if np.sign(own[x] - own[y]) != np.sign(pbe[x] - pbe[y])]
order["mh1_omat_pbe_own_minimum"] = len(wrong_own)
for m in MODELS:
    wrong = [(x, y) for x, y in pairs if np.sign(em[(m, x)] - em[(m, y)]) != np.sign(pbe[x] - pbe[y])]
    order[m] = dict(pairs_ordered_wrongly=len(wrong), wrong_pairs=[f"{x}-{y}" for x, y in wrong])
    print(f"C3 {m:<13s}: {len(wrong)} of {len(pairs)} pairs wrong {[f'{x}-{y}' for x, y in wrong] if wrong else ''}")
print(f"C3 MH-1 omat_pbe own-minimum column: {len(wrong_own)} of {len(pairs)} pairs wrong")
# C4
stats, words = {}, {}
for m in MODELS:
    e = [em[(m, n)] - pbe[n] for n in names]
    w = [rule_a(x) for x in e]
    stats[m] = dict(mean_error_eV=round(float(np.mean(e)), 4), min_error_eV=round(min(e), 4), max_error_eV=round(max(e), 4), words={k: w.count(k) for k in ("agrees", "intermediate", "overbinds", "underbinds")})
    print(f"C4 {m:<13s}: mean {stats[m]['mean_error_eV']:+.3f} eV, range {stats[m]['min_error_eV']:+.3f} to {stats[m]['max_error_eV']:+.3f}; words {stats[m]['words']}")
table = []
for r in sorted(ok, key=lambda x: x["calc"]):
    table.append(dict(calc=r["calc"], batch=r["batch"], E_ads_PBE_single_point_eV=r["E_ads_PBE_single_point_eV"], E_ads_PBE_relaxed_eV=r["E_ads_PBE_last_eV"], gain_eV=r["gain_eV"],
                      R3=r.get("R3", ""), E_ads_MH1_own_eV=r["E_ads_MH1_own_eV"], R1_error_eV=r["R1_error_eV"], R1_reading=r["R1_reading"],
                      **{f"err_{m}": round(em[(m, r["calc"])] - pbe[r["calc"]], 4) for m in MODELS}, E_ads_PBE_D3_not_relaxed_eV=r.get("E_ads_PBE_D3_not_relaxed_eV", "")))
with open(OUT / "au211_eight_relaxed.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(table[0]))
    w.writeheader()
    w.writerows(table)
json.dump(dict(left_out=left_out, C1_verdict=verdict, C1_errors=errs, gains=dict(min=min(gains), max=max(gains), mean=float(np.mean(gains))),
               R3_different=diff_struct, C3_ordering=order, C4=stats), open(OUT / "au211_eight_summary.json", "w"), indent=1, default=str)
print("wrote", OUT)
