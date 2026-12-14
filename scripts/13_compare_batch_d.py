# %% 13  PBE+D3(BJ) single points: what does dispersion do to the Au(111) + C2H2 picture?
# Reads qe_outputs/r26y_fetch4/{b8,b9,b10}/<calc>/pw.out (raw copy of the r26y results). For each of the nine slab + C2H2
# geometries (a_top, a_bridge, a_hcp: PBE-relaxed physisorbed, Batch A; mp0_*, mpa0_*: model-relaxed bonded, Batch B) and the
# two references (clean slab, gas), QE gives the total energy with D3(BJ, no three-body) and prints the dispersion term.
#   E_ads(PBE+D3) = E_tot(slab+C2H2) - E_tot(clean) - E_tot(gas), all totals with D3
#   E_ads(PBE)    = the same with the D3 terms removed;  dD3 = E_ads(PBE+D3) - E_ads(PBE)
# Checks built in (the numbers are not used for any claim unless they pass):
#   (1) reproducibility: the PBE part of each new run equals the energy of the earlier PBE run at the same geometry, |diff| <= 1 meV
#   (2) independent D3: dD3 of every E_ads from QE against torch-dftd (D3 BJ, PBE, no three-body, 3D periodic as in QE),
#       |QE - local| <= 10 meV   (absolute D3 energies are reported but not gated)
# READING RULE for physisorbed against bonded, fixed on 2 Dec 2026 before any D3 output existed: at each site type
#   diff = E_ads(PBE+D3, model-relaxed bonded geometry) - E_ads(PBE+D3, PBE-relaxed physisorbed geometry)
#   "bonded favoured" if diff < -0.05 eV, "physisorbed favoured" if diff > +0.05 eV, otherwise "not resolved".
#   Both geometries are unrelaxed with respect to D3 (they are PBE-relaxed or model-relaxed), so this is a statement about
#   energies at those geometries, not about the D3 minimum.
# Runs as one Jupyter cell or as `python scripts/13_compare_batch_d.py`. Not checked independently until check_batch_d.py agrees.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch4"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "08_batchD"))        # OUT_DIR only for tests
MANIFEST = HERE / "results" / "06_batchB" / "manifest_d3_b8b10.csv"
ADS_CSV = HERE / "results" / "02_tables" / "adsorption_all.csv"
A = HERE / "qe_outputs" / "batchA_fetch3"
B = HERE / "qe_outputs" / "r26y_fetch2"
OLD = {"gas": A / "relax_bridge/relax_gas/pw.out", "clean": A / "relax_top/relax_clean/pw.out",
       "a_top": A / "relax_top/relax_top/pw.out", "a_bridge": A / "relax_bridge/relax_bridge/pw.out",
       "a_hcp": A / "relax_hcp/relax_hcp/pw.out",
       **{f"{m}_{s}": B / j / f"{m}_{s}" / "pw.out" for m, j in (("mp0", "b3"), ("mpa0", "b4")) for s in ("top", "bridge", "hcp")}}
RY = 13.605693123
TOL_REPRO_MEV, TOL_D3_MEV, MARGIN = 1.0, 10.0, 0.05
MODEL_OF = {"mp0": "mp0_medium", "mpa0": "mpa0_medium"}
# --------------------------------------------------------------------------


def last_bang(path):
    return float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", path.read_text(errors="replace"), re.M)[-1]) * RY


def d3_term(path):
    t = path.read_text(errors="replace")
    m = re.findall(r"DFT-D3 Dispersion\s+=\s+(-?\d+\.\d+)\s+Ry", t)              # QE 7.5 format, seen in the gas output
    if not m:
        m = re.findall(r"Dispersion Correction\s+=\s+(-?\d+\.\d+)\s+Ry", t)     # older format, fallback
    return float(m[-1]) * RY if m else None


def local_d3(path_in):
    import torch
    from ase.io import read
    from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator
    a = read(path_in, format="espresso-in")
    a.pbc = True
    a.calc = TorchDFTD3Calculator(device="cpu", damping="bj", xc="pbe", dtype=torch.float64, abc=False)
    return a.get_potential_energy()


OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(MANIFEST)))
data = {}
for r in rows:
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if f.exists() and "JOB DONE" in f.read_text(errors="replace"):
        d3 = d3_term(f)
        if d3 is None:
            print(f"{r['calc_dir']:<10s} finished but no D3 dispersion line found: output format not as assumed")
            continue
        tot = last_bang(f)
        data[r["calc_dir"]] = dict(total=tot, d3_qe=d3, pbe_part=tot - d3, d3_local=local_d3(FETCH / r["job"] / r["calc_dir"] / "pw.in"))
    else:
        print(f"{r['calc_dir']:<10s} not finished or not fetched yet")

print("\nabsolute D3 energy (eV), QE against torch-dftd, and reproducibility of the PBE part against the earlier PBE run:")
repro_ok = True
for n, d in data.items():
    old = last_bang(OLD[n]) if OLD[n].exists() else None
    d["repro_meV"] = None if old is None else (d["pbe_part"] - old) * 1000
    if d["repro_meV"] is not None and abs(d["repro_meV"]) > TOL_REPRO_MEV:
        repro_ok = False
    repro_txt = "n/a" if d["repro_meV"] is None else "%+.4f meV" % d["repro_meV"]
    print(f"  {n:<10s} QE {d['d3_qe']:+.5f}  local {d['d3_local']:+.5f}  diff {1000 * (d['d3_qe'] - d['d3_local']):+7.2f} meV   "
          f"PBE part vs earlier run: {repro_txt}")

table, d3_ok = [], True
if "gas" in data and "clean" in data:
    g, c = data["gas"], data["clean"]
    phys = {}
    ads = {(r["model"], r["label"]): r for r in csv.DictReader(open(ADS_CSV))}
    for n, d in data.items():
        if n in ("gas", "clean"):
            continue
        e_d3 = d["total"] - c["total"] - g["total"]
        e_pbe = d["pbe_part"] - c["pbe_part"] - g["pbe_part"]
        dd3 = e_d3 - e_pbe
        dd3_loc = d["d3_local"] - c["d3_local"] - g["d3_local"]
        gap = 1000 * (dd3 - dd3_loc)
        d3_ok &= abs(gap) <= TOL_D3_MEV
        site = n.split("_")[1]
        row = dict(calc=n, kind="PBE-relaxed physisorbed (Batch A)" if n.startswith("a_") else "model-relaxed bonded (Batch B)", site=site,
                   E_ads_PBE_eV=round(e_pbe, 4), dD3_QE_eV=round(dd3, 4), dD3_local_eV=round(dd3_loc, 4), QE_minus_local_meV=round(gap, 2),
                   E_ads_PBE_D3_eV=round(e_d3, 4))
        if not n.startswith("a_"):
            m = n.split("_")[0]
            model_e = float(ads[(MODEL_OF[m], f"Au111_{site}_para")]["E_ads_eV"])
            row.update(E_ads_model_own_min_eV=model_e, model_minus_PBE_eV=round(model_e - e_pbe, 4), model_minus_PBE_D3_eV=round(model_e - e_d3, 4))
        else:
            phys[site] = e_d3
        table.append(row)
    print("\nE_ads (eV):")
    for t in table:
        print(f"  {t['calc']:<10s} PBE {t['E_ads_PBE_eV']:+.3f}   dD3 {t['dD3_QE_eV']:+.3f} (local {t['dD3_local_eV']:+.3f}, gap {t['QE_minus_local_meV']:+.1f} meV)   PBE+D3 {t['E_ads_PBE_D3_eV']:+.3f}")
    readings = {}
    for t in table:
        if t["kind"].startswith("model") and t["site"] in phys:
            diff = t["E_ads_PBE_D3_eV"] - phys[t["site"]]
            readings[t["calc"]] = (round(diff, 4), "bonded favoured" if diff < -MARGIN else ("physisorbed favoured" if diff > MARGIN else "not resolved"))
    print("\nbonded (model-relaxed) minus physisorbed (PBE-relaxed), PBE+D3 energies at those geometries:")
    for k, (diff, word) in readings.items():
        print(f"  {k:<10s} {diff:+.3f} eV -> {word}")
    gate = dict(PBE_part_reproduces_earlier_runs=repro_ok, QE_D3_agrees_with_torch_dftd=d3_ok)
    print(f"\ngates: {gate}")
    with open(OUT / "pbe_d3_adsorption.csv", "w", newline="") as fh:
        cols = []
        for t in table:
            cols += [k for k in t if k not in cols]
        w = csv.DictWriter(fh, fieldnames=cols, restval="")
        w.writeheader()
        w.writerows(table)
    json.dump(dict(n_done=len(data), n_expected=len(rows), gates=gate, tolerances_meV=dict(repro=TOL_REPRO_MEV, d3=TOL_D3_MEV),
                   readings={k: v[1] for k, v in readings.items()}, margin_eV=MARGIN), open(OUT / "batchD_summary.json", "w"), indent=1)
    print(f"{len(data)} of {len(rows)} calculations read; wrote {OUT}")
else:
    print("\nreferences (gas, clean) not available yet")
