# %% 23  PBE and PBE+D3 along the MH-1 NEB path (Au(111) bridge, physisorbed -> bonded): do the models have the right landscape in between?
# Reads qe_outputs/r26y_fetch7/{b19,b20}/f1..f7/pw.out (raw copy of the r26y results) and assembles the nine-image profile:
#   image 0  PBE-relaxed physisorbed bridge (Batch A; PBE+D3 from Batch D a_bridge)
#   images 1-7  PBE+D3 single points of this batch (PBE part = total minus QE's printed D3 term)
#   image 8  PBE-relaxed bonded bridge (Batch C r26b5; PBE+D3 from the PBE energy plus torch-dftd D3, an estimate for this image only)
#   E_ads = E(image) - E(clean slab, PBE relaxed) - E(gas, PBE relaxed), with D3 energies of the same references for the PBE+D3 column
# The model profiles along the same images are read from results/13_neb/neb_mh1_profile.csv (written by 21_neb_mh1.py, four models,
# E_ads with the model's energies of the PBE-relaxed clean slab and gas).
# GATE (fixed on 2 Dec 2026 before any output of this batch existed): QE's D3 energy of each of the seven images equals torch-dftd
# (BJ, PBE, no three-body) within 1 meV in absolute energy; every output finished with one converged SCF.
# READING RULES (same date, same condition):
#   barrier(X) = max over images 0..8 of E_ads(X) - E_ads(X, image 0). PBE: "barrier" if > 0.05 eV, otherwise "no barrier (<= 0.05 eV)".
#     This is the barrier ALONG THE MH-1 PATH; a PBE minimum-energy path can only be lower.
#   per model: "agrees on the barrier" if |barrier(model) - barrier(PBE)| <= 0.10 eV; "misses the barrier" if PBE has one and the
#     model has none (<= 0.05 eV); "invents a barrier" if PBE has none and the model has one; otherwise "differs".
#   profile error per image i = [E_model(i) - E_model(0)] - [E_PBE(i) - E_PBE(0)]; reading: "profile agrees" if max |error| <= 0.10 eV;
#     "overbinds along the path" if any error <= -0.25 eV; "underbinds along the path" if any error >= +0.25 eV; otherwise "intermediate".
#   PBE (without D3) is the primary comparison for the models (trained on PBE-type data without dispersion); PBE+D3 is reported next to it.
# Runs as `python scripts/23_compare_batch_f.py`. Not checked independently until check_batch_f.py agrees.

from pathlib import Path
import csv
import json
import os
import re

import numpy as np
from ase.io import read

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch7"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "14_batchF"))
A = HERE / "qe_outputs" / "batchA_fetch3"
C3 = HERE / "qe_outputs" / "r26y_fetch3"
D4 = HERE / "qe_outputs" / "r26y_fetch4"
PROFILE = HERE / "results" / "13_neb" / "neb_mh1_profile.csv"
IMAGES = HERE / "results" / "13_neb" / "neb_mh1_images.extxyz"
RY = 13.605693123
TOL_D3_MEV, BARRIER_MIN, TOL_BARRIER, TOL_AGREE, TOL_OVER = 1.0, 0.05, 0.10, 0.10, 0.25
JOB_OF = {1: "b19", 2: "b19", 3: "b19", 4: "b19", 5: "b20", 6: "b20", 7: "b20"}
MODELS = ["mh1_omat_pbe", "mp0_medium", "mpa0_medium", "mh1_oc20"]
# --------------------------------------------------------------------------


def bangs(t):
    return [float(x) * RY for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)]


def d3s(t):
    return [float(x) * RY for x in re.findall(r"DFT-D3 Dispersion\s+=\s+(-?\d+\.\d+)\s+Ry", t)]


def rd(p):
    return p.read_text(errors="replace")


OUT.mkdir(parents=True, exist_ok=True)
imgs = read(IMAGES, index=":")
have = {}
for k, job in JOB_OF.items():
    f = FETCH / job / f"f{k}" / "pw.out"
    if f.exists() and "JOB DONE" in rd(f) and len(bangs(rd(f))) == 1:
        have[k] = f
    else:
        print(f"image {k}: not finished or not fetched yet")
if len(have) < 7:
    print(f"{len(have)} of 7 images available; nothing to compare yet")
    raise SystemExit(0)

import torch
from torch_dftd.torch_dftd3_calculator import TorchDFTD3Calculator

d3calc = TorchDFTD3Calculator(device="cpu", damping="bj", xc="pbe", dtype=torch.float64, abc=False)


def d3_local(at):
    b = at.copy()
    b.pbc = True
    b.calc = d3calc
    return b.get_potential_energy()


# references
pbe_clean, pbe_gas = bangs(rd(A / "relax_top/relax_clean/pw.out"))[-1], bangs(rd(A / "relax_bridge/relax_gas/pw.out"))[-1]
t_cl, t_ga = rd(D4 / "b8/clean/pw.out"), rd(D4 / "b8/gas/pw.out")
d3_clean, d3_gas = d3s(t_cl)[-1], d3s(t_ga)[-1]
# image energies, PBE parts and D3
pbe_part, d3_qe, gap = {}, {}, {}
gate = True
for k, f in have.items():
    t = rd(f)
    tot, d3 = bangs(t)[-1], d3s(t)[-1]
    pbe_part[k], d3_qe[k] = tot - d3, d3
    gap[k] = 1000 * (d3 - d3_local(read(f, format="espresso-out", index=-1)))
    gate &= abs(gap[k]) <= TOL_D3_MEV
t_a = rd(D4 / "b8/a_bridge/pw.out")
pbe_part[0], d3_qe[0] = bangs(t_a)[-1] - d3s(t_a)[-1], d3s(t_a)[-1]
b5 = C3 / "b5/mp0_bridge/pw.out"
pbe_part[8] = bangs(rd(b5))[-1]
d3_qe[8] = d3_local(read(b5, format="espresso-out", index=-1))             # estimate for this image only (torch-dftd)
ads_pbe = np.array([pbe_part[k] - pbe_clean - pbe_gas for k in range(9)])
ads_d3 = np.array([pbe_part[k] + d3_qe[k] - (pbe_clean + d3_clean) - (pbe_gas + d3_gas) for k in range(9)])
prof = list(csv.DictReader(open(PROFILE)))
rows = [dict(image=k, closest_C_Au_A=prof[k]["closest_C_Au_A"], E_ads_PBE_eV=round(float(ads_pbe[k]), 4), E_ads_PBE_D3_eV=round(float(ads_d3[k]), 4),
             D3_QE_minus_local_meV=(round(gap[k], 3) if k in gap else None), **{f"E_ads_{m}_eV": float(prof[k][f"E_ads_{m}_eV"]) for m in MODELS}) for k in range(9)]
with open(OUT / "neb_path_profile.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("image  C-Au   PBE      PBE+D3   " + "  ".join(f"{m[:12]:>12s}" for m in MODELS))
for r in rows:
    print(f"{r['image']:>3d}   {float(r['closest_C_Au_A']):5.2f}  {r['E_ads_PBE_eV']:+7.3f}  {r['E_ads_PBE_D3_eV']:+7.3f}   " + "  ".join(f"{r[f'E_ads_{m}_eV']:+12.3f}" for m in MODELS))
print(f"gate (QE D3 against torch-dftd, <= {TOL_D3_MEV} meV, images 1-7): {gate}; largest {max(abs(v) for v in gap.values()):.3f} meV")

barrier = lambda e: float(np.max(e - e[0]))
b_pbe, b_d3 = barrier(ads_pbe), barrier(ads_d3)
kind_pbe = "barrier" if b_pbe > BARRIER_MIN else "no barrier (<= 0.05 eV)"
print(f"\nPBE barrier along the MH-1 path: {b_pbe:+.3f} eV at image {int(np.argmax(ads_pbe - ads_pbe[0]))} -> {kind_pbe};  PBE+D3: {b_d3:+.3f} eV at image {int(np.argmax(ads_d3 - ads_d3[0]))}")
summary = dict(gate_D3_QE_vs_local=bool(gate), PBE_barrier_eV=round(b_pbe, 4), PBE_D3_barrier_eV=round(b_d3, 4), PBE_reading=kind_pbe, models={})
for m in MODELS:
    e = np.array([float(prof[k][f"E_ads_{m}_eV"]) for k in range(9)])
    b = barrier(e)
    if abs(b - b_pbe) <= TOL_BARRIER:
        rb = "agrees on the barrier"
    elif b_pbe > BARRIER_MIN and b <= BARRIER_MIN:
        rb = "misses the barrier"
    elif b_pbe <= BARRIER_MIN and b > BARRIER_MIN:
        rb = "invents a barrier"
    else:
        rb = "differs"
    err = (e - e[0]) - (ads_pbe - ads_pbe[0])
    rp = "profile agrees" if np.abs(err).max() <= TOL_AGREE else ("overbinds along the path" if err.min() <= -TOL_OVER else ("underbinds along the path" if err.max() >= TOL_OVER else "intermediate"))
    summary["models"][m] = dict(barrier_eV=round(b, 4), barrier_reading=rb, max_abs_profile_error_eV=round(float(np.abs(err).max()), 4), profile_reading=rp)
    print(f"  {m:<13s} barrier {b:+.3f} eV -> {rb};  profile error max |{np.abs(err).max():.3f}| eV (min {err.min():+.3f}, max {err.max():+.3f}) -> {rp}")
json.dump(summary, open(OUT / "batchF_summary.json", "w"), indent=1)
print("wrote", OUT)
