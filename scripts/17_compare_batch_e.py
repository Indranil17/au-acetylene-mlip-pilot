# %% 17  PBE+D3(BJ) RELAXATIONS (Batch E, r26b11 to r26b15): bonded against physisorbed at D3 minima, and the models with D3 added
# Reads qe_outputs/r26y_fetch5/{b11..b15}/<calc>/pw.out (raw copy of the r26y results; partial outputs are read for the
# first-energy gate, final numbers only from finished and converged relaxations).
#   E_ads(PBE+D3, relaxed) = E_tot(slab+C2H2) - E_tot(clean, relaxed with D3) - E_tot(gas, relaxed with D3), all totals with D3
# GATES, fixed on 2 Dec 2026 before any output of Batch E existed (do not change them after seeing the numbers):
#   G1  first-energy reproduction: the first SCF of each relaxation is a PBE+D3 single point at a known geometry:
#       gas, clean, phys_top, phys_bridge: equals the Batch D total energy of the same geometry within 1 meV;
#       bonded_bridge, bonded_hcp: E_ads at the start (with the D3-relaxed references of b11, or Batch D references before
#       those finish) equals the torch-dftd estimate of 14_d3_at_relaxed_bonded.py within 10 meV
#   G2  every relaxation finished with 'bfgs converged' and a largest free-atom force component <= 25.7 meV/A (1e-3 Ry/bohr)
# READING RULES (apply to converged relaxations only):
#   structure type from the closest C-Au distance of the final geometry: "bonded" < 2.8 A, "physisorbed" >= 3.0 A, else "intermediate"
#   "became bonded"  a relaxation started from a physisorbed structure that ends below 2.8 A
#   diff = E_ads(best bonded final) - E_ads(best physisorbed final), best = lowest E_ads among the finals of that type:
#     "bonded favoured" if diff < -0.05 eV, "physisorbed favoured" if diff > +0.05 eV, otherwise "not resolved"
#   site contrast (bridge against hcp bonded; top against bridge physisorbed) is claimed only if the two E_ads differ by > 0.05 eV
# MODELS WITH D3 (part C, computed here from the finals, no DFT): each MACE model (MP-0, MPA-0, MH-1 omat_pbe, MH-1 oc20) evaluated
#   at each PBE+D3 final geometry plus torch-dftd D3(BJ, PBE, no three-body) on top, with the model/torch-dftd energies of the
#   D3-relaxed clean slab and gas as references; error = model+D3 minus PBE+D3. Same wording as Batch B/part A:
#   "agrees" |error| <= 0.10 eV, "overbinds" error <= -0.25 eV, "underbinds" error >= +0.25 eV, otherwise "intermediate".
#   The models were trained on PBE-type data without dispersion; adding D3 is a common practice, not a property of the models.
# Runs as `python scripts/17_compare_batch_e.py`. Not checked independently until check_batch_e.py agrees.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np
from ase.io import read

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch5"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "10_batchE"))               # OUT_DIR only for tests
MANIFEST = HERE / "results" / "06_batchB" / "manifest_d3_relax_b11b15.csv"
D4 = HERE / "qe_outputs" / "r26y_fetch4"
EST14 = HERE / "results" / "08_batchD" / "d3_at_relaxed_bonded.csv"
RY = 13.605693123
CONTACT, FALLBACK, MARGIN, F_THR = 2.8, 3.0, 0.05, 25.7
TOL_FIRST_MEV, TOL_EST_MEV = 1.0, 10.0
CACHE = Path.home() / ".cache" / "mace"
MODELS = {"mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None), "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
          "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"), "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe")}
BATCH_D = {"d3_gas": ("b8", "gas"), "d3_clean": ("b8", "clean"), "d3_phys_top": ("b8", "a_top"), "d3_phys_bridge": ("b8", "a_bridge")}
EST_OF = {"d3_bonded_bridge": "mp0_bridge", "d3_bonded_hcp": "mp0_hcp"}
# --------------------------------------------------------------------------


def bangs(t):
    return [float(x) * RY for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)]


def d3s(t):
    return [float(x) * RY for x in re.findall(r"DFT-D3 Dispersion\s+=\s+(-?\d+\.\d+)\s+Ry", t)]


def rule_a(e):
    return "agrees" if abs(e) <= 0.10 else ("overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate"))


def contacts(at):
    c = [a.index for a in at if a.symbol == "C"]
    au = [a.index for a in at if a.symbol == "Au"]
    d = np.array([[at.get_distance(i, j, mic=True) for j in au] for i in c])
    return float(d.min()), int((d.min(axis=0) < CONTACT).sum()), float(at.get_distance(c[0], c[1], mic=True))


OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(MANIFEST)))
info = {}
for r in rows:
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists():
        print(f"{r['calc_dir']:<18s} not fetched yet")
        continue
    t = f.read_text(errors="replace")
    e, d = bangs(t), d3s(t)
    done = "JOB DONE" in t
    conv = ("bfgs converged" in t) or ("End of BFGS" in t)
    info[r["calc_dir"]] = dict(path=f, text=t, e=e, d3=d, done=done, conv=conv and done)
    print(f"{r['calc_dir']:<18s} {len(e)} SCF energies, finished={done}, bfgs converged={conv and done}")

# ---- G1: first-energy reproduction
gate1 = {}
batch_d_e = {}
for n, (job, c) in BATCH_D.items():
    fd = D4 / job / c / "pw.out"
    batch_d_e[n] = bangs(fd.read_text(errors="replace"))[-1]
for n, v in info.items():
    if not v["e"]:
        continue
    if n in BATCH_D:
        dev = 1000 * (v["e"][0] - batch_d_e[n])
        gate1[n] = abs(dev) <= TOL_FIRST_MEV
        print(f"G1 {n:<18s} first PBE+D3 energy minus Batch D total: {dev:+.4f} meV -> {'ok' if gate1[n] else 'FAIL'}")

# references (D3-relaxed if finished, otherwise Batch D totals just for the first-energy comparison of the bonded starts)
def ref(n):
    v = info.get(n)
    return v["e"][-1] if v and v["conv"] else None

est = {r["calc"]: float(r["E_ads_PBE_plus_D3_estimate_eV"]) for r in csv.DictReader(open(EST14))}
for n, key in EST_OF.items():
    v = info.get(n)
    if v and v["e"]:
        gas0 = info["d3_gas"]["e"][0] if "d3_gas" in info and info["d3_gas"]["e"] else batch_d_e["d3_gas"]
        clean0 = info["d3_clean"]["e"][0] if "d3_clean" in info and info["d3_clean"]["e"] else batch_d_e["d3_clean"]
        e_start = v["e"][0] - clean0 - gas0                     # references at their PBE-relaxed start geometries, the ones the estimate used
        dev = 1000 * (e_start - est[key])
        gate1[n] = abs(dev) <= TOL_EST_MEV
        print(f"G1 {n:<18s} E_ads(PBE+D3) at the PBE start {e_start:+.4f} eV against the torch-dftd estimate {est[key]:+.4f}: {dev:+.2f} meV -> {'ok' if gate1[n] else 'FAIL'}")

# ---- finals
final_rows, gate2 = [], {}
if all(ref(n) is not None for n in ("d3_gas", "d3_clean")):
    e_gas, e_clean = ref("d3_gas"), ref("d3_clean")
    for n, v in info.items():
        if n in ("d3_gas", "d3_clean"):
            continue
        if not v["conv"]:
            print(f"{n:<18s} not finished or not converged yet; no final")
            continue
        at = read(v["path"], format="espresso-out", index=-1)
        f = at.get_forces()
        fixed = [i for i, a in enumerate(at) if a.symbol == "Au"]
        z = at.positions[:, 2]
        fixed = sorted(fixed, key=lambda i: z[i])[:18]
        free = [i for i in range(len(at)) if i not in fixed]
        fmax = float(np.abs(f[free]).max() * 1000)
        gate2[n] = fmax <= F_THR
        d_min, n_c, d_cc = contacts(at)
        typ = "bonded" if d_min < CONTACT else ("physisorbed" if d_min >= FALLBACK else "intermediate")
        e_ads = v["e"][-1] - e_clean - e_gas
        e_ads_start = v["e"][0] - e_clean - e_gas
        final_rows.append(dict(calc=n, steps=len(v["e"]), E_ads_PBE_D3_start_geometry_eV=round(e_ads_start, 4), E_ads_PBE_D3_relaxed_eV=round(e_ads, 4),
                               relaxation_gain_eV=round(e_ads - e_ads_start, 4), closest_C_Au_A=round(d_min, 3), n_au_contact=n_c, CC_A=round(d_cc, 3),
                               fmax_free_meV_per_A=round(fmax, 1), type=typ,
                               became_bonded=bool(n.startswith("d3_phys") and typ == "bonded")))
    for r in final_rows:
        print(f"  {r['calc']:<18s} E_ads {r['E_ads_PBE_D3_relaxed_eV']:+.3f} eV (start {r['E_ads_PBE_D3_start_geometry_eV']:+.3f}, gain {r['relaxation_gain_eV']:+.3f})  "
              f"C-Au {r['closest_C_Au_A']:.2f} A  C-C {r['CC_A']:.3f}  fmax {r['fmax_free_meV_per_A']:.1f}  -> {r['type']}{' (became bonded)' if r['became_bonded'] else ''}")
else:
    print("\nreferences (D3-relaxed gas and clean slab) not finished yet; no relaxed E_ads")

# ---- reading
reading = {}
bonded = [r for r in final_rows if r["type"] == "bonded"]
phys = [r for r in final_rows if r["type"] == "physisorbed"]
if bonded and phys:
    b, p = min(bonded, key=lambda r: r["E_ads_PBE_D3_relaxed_eV"]), min(phys, key=lambda r: r["E_ads_PBE_D3_relaxed_eV"])
    diff = b["E_ads_PBE_D3_relaxed_eV"] - p["E_ads_PBE_D3_relaxed_eV"]
    reading["bonded_vs_physisorbed"] = dict(best_bonded=b["calc"], best_physisorbed=p["calc"], diff_eV=round(diff, 4),
                                            reading="bonded favoured" if diff < -MARGIN else ("physisorbed favoured" if diff > MARGIN else "not resolved"))
    print(f"\nbest bonded {b['calc']} {b['E_ads_PBE_D3_relaxed_eV']:+.3f} eV minus best physisorbed {p['calc']} {p['E_ads_PBE_D3_relaxed_eV']:+.3f} eV = {diff:+.3f} eV -> {reading['bonded_vs_physisorbed']['reading']}")
elif final_rows:
    print("\nno bonded/physisorbed pair among the converged finals yet")
for pair, typ in ((("d3_bonded_bridge", "d3_bonded_hcp"), "bonded"), (("d3_phys_top", "d3_phys_bridge"), "physisorbed")):
    es = {r["calc"]: r["E_ads_PBE_D3_relaxed_eV"] for r in final_rows if r["calc"] in pair}
    if len(es) == 2:
        d = es[pair[0]] - es[pair[1]]
        reading[f"site_contrast_{typ}"] = dict(diff_eV=round(d, 4), claim=abs(d) > MARGIN)
        print(f"site contrast {typ}: {pair[0]} minus {pair[1]} = {d:+.3f} eV -> {'claimed' if abs(d) > MARGIN else 'not claimed (<= 0.05 eV)'}")

# ---- part C: models plus D3 at the PBE+D3 geometries
model_rows = []
if final_rows and all(ref(n) is not None for n in ("d3_gas", "d3_clean")):
    import torch
    from mace.calculators import MACECalculator
    from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

    d3calc = TorchDFTD3Calculator(device="cpu", damping="bj", xc="pbe", dtype=torch.float64, abc=False)

    def e_d3(at):
        a = at.copy()
        a.pbc = True
        a.calc = d3calc
        return a.get_potential_energy()

    geo = {n: read(info[n]["path"], format="espresso-out", index=-1) for n in ("d3_gas", "d3_clean")}
    for r in final_rows:
        geo[r["calc"]] = read(info[r["calc"]]["path"], format="espresso-out", index=-1)
    for m, (p, h) in MODELS.items():
        calc = MACECalculator(model_paths=str(p), device="cpu", default_dtype="float64", **({"head": h} if h else {}))

        def e_tot(at):
            b = at.copy()
            b.calc = calc
            return b.get_potential_energy() + e_d3(at)

        ec, eg = e_tot(geo["d3_clean"]), e_tot(geo["d3_gas"])
        for r in final_rows:
            ea = e_tot(geo[r["calc"]]) - ec - eg
            err = ea - r["E_ads_PBE_D3_relaxed_eV"]
            model_rows.append(dict(model=m, structure=r["calc"], E_ads_model_plus_D3_eV=round(ea, 4), E_ads_PBE_D3_eV=r["E_ads_PBE_D3_relaxed_eV"],
                                   error_eV=round(err, 4), reading=rule_a(err)))
            print(f"C {m:<13s} {r['calc']:<18s} model+D3 {ea:+.3f}  PBE+D3 {r['E_ads_PBE_D3_relaxed_eV']:+.3f}  error {err:+.3f} -> {rule_a(err)}")
    with open(OUT / "models_plus_D3_at_PBE_D3_geometries.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(model_rows[0]))
        w.writeheader()
        w.writerows(model_rows)

if final_rows:
    with open(OUT / "pbe_d3_relaxed.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(final_rows[0]))
        w.writeheader()
        w.writerows(final_rows)
json.dump(dict(gates=dict(G1_first_energy=gate1, G2_converged_and_forces=gate2), readings=reading,
               models={f"{r['model']}|{r['structure']}": r["reading"] for r in model_rows}, margin_eV=MARGIN), open(OUT / "batchE_summary.json", "w"), indent=1)
print(f"\ngates: G1 {gate1}  G2 {gate2}\nwrote {OUT}")
