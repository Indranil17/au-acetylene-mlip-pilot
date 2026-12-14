# %% 18  Au(211) + C2H2: MH-1 (omat_pbe) relaxed from the builder start AND from the MP-0 relaxed (bonded) geometry (Tier 1, laptop, no DFT)
# Why: on Au(111) the MH-1 relaxations from the builder starts ended physisorbed, yet MH-1 has a bonded minimum within 0.1 eV of
# PBE's (15_models_at_pbe_bonded.py). So a single start per site under-reports MH-1's binding. On Au(211) the Tier 1 MH-1 omat_pbe
# results already differ by site (bonded edge sites -0.10 to -0.17 eV, terrace and edge-bridge sites physisorbed, -0.02 to -0.04 eV).
# This script relaxes MH-1 omat_pbe also from the MP-0 geometry of every site and lists the distinct structures, so that PBE
# single points can be staged at every distinct MH-1 structure (next script). Nothing here is a PBE result or a claim of accuracy.
# Reading per relaxed structure (same words as 15, MH-1 landscape only): converged and closest C-Au < 2.8 A "bonded"; >= 3.0 A
# "physisorbed"; otherwise "intermediate". Two structures of one site are "distinct" if their E_ads differ by more than 0.01 eV
# or their closest C-Au by more than 0.05 A or their molecule atoms by more than 0.3 A (largest coordinate difference).
# Runs as `python scripts/18_au211_mh1_starts.py`. Writes results/11_au211/.

from pathlib import Path
import csv

import numpy as np
from ase.constraints import FixAtoms
from ase.io import read, write
from ase.optimize import BFGS

HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CACHE = Path.home() / ".cache" / "mace"
MH1 = (CACHE / "mace-mh-1.model", "omat_pbe")
RELAX = HERE / "results" / "01_relax"
OUT = HERE / "results" / "11_au211"
FMAX, MAX_STEPS, CONTACT, FALLBACK = 0.02, 600, 2.8, 3.0

from mace.calculators import MACECalculator

calc = MACECalculator(model_paths=str(MH1[0]), device="cpu", default_dtype="float64", head=MH1[1])
OUT.mkdir(parents=True, exist_ok=True)


def by_label(model):
    return {a.info["label"]: a for a in read(RELAX / model / "relaxed.extxyz", index=":")}


mh, mp = by_label("mh1_omat_pbe"), by_label("mp0_medium")
energies = {(r["model"], r["label"]): float(r["E_eV"]) for r in csv.DictReader(open(RELAX / "energies.csv"))}
e_clean, e_gas = energies[("mh1_omat_pbe", "Au211_clean")], energies[("mh1_omat_pbe", "C2H2_gas")]
labels = [k for k in mh if k.startswith("Au211_") and k != "Au211_clean"]


def describe(at):
    c = [a.index for a in at if a.symbol == "C"]
    au = [a.index for a in at if a.symbol == "Au"]
    d = np.array([[at.get_distance(i, j, mic=True) for j in au] for i in c])
    return float(d.min()), int((d.min(axis=0) < CONTACT).sum()), float(at.get_distance(c[0], c[1], mic=True))


rows, keep = [], []
for lab in labels:
    cand = {"builder_start": mh[lab].copy()}
    g = mp[lab].copy()
    fixed = g.arrays["fixed"].astype(bool)
    g.set_constraint(FixAtoms(mask=fixed))
    g.calc = calc
    opt = BFGS(g, logfile=None, maxstep=0.1)
    conv = bool(opt.run(fmax=FMAX, steps=MAX_STEPS))
    g.set_constraint()
    g.calc = None
    g.arrays["fixed"] = fixed.astype(int)
    cand["MP0_start"] = g
    cand_conv = {"builder_start": True, "MP0_start": conv}
    for src, at in cand.items():
        b = at.copy()
        b.calc = calc
        e = b.get_potential_energy()
        d_min, n_c, d_cc = describe(at)
        typ = "bonded" if d_min < CONTACT else ("physisorbed" if d_min >= FALLBACK else "intermediate")
        rows.append(dict(label=lab, source=src, converged=cand_conv[src], E_ads_MH1_omat_pbe_eV=round(e - e_clean - e_gas, 4), closest_C_Au_A=round(d_min, 3),
                         n_au_contact=n_c, CC_A=round(d_cc, 3), type=typ))
        print(f"{lab:<32s} {src:<14s} E_ads {e - e_clean - e_gas:+.3f} eV  C-Au {d_min:.2f} A ({n_c} Au<2.8)  C-C {d_cc:.3f}  -> {typ}{'' if cand_conv[src] else ' (NOT converged)'}", flush=True)
    a, b = cand["builder_start"], cand["MP0_start"]
    r1, r2 = rows[-2], rows[-1]
    ci = [i for i, s in enumerate(a.get_chemical_symbols()) if s in "CH"]
    # molecule coordinates compared after removing any rigid shift of the slab (both structures share the same fixed layers)
    dmol = float(np.abs(a.positions[ci] - b.positions[ci]).max())
    distinct = abs(r1["E_ads_MH1_omat_pbe_eV"] - r2["E_ads_MH1_omat_pbe_eV"]) > 0.01 or abs(r1["closest_C_Au_A"] - r2["closest_C_Au_A"]) > 0.05 or dmol > 0.3
    keep.append((lab, "builder_start", a, r1))
    if distinct:
        keep.append((lab, "MP0_start", b, r2))
    print(f"   -> {'two distinct structures' if distinct else 'same structure'} (largest molecule-atom coordinate difference {dmol:.2f} A)")

with open(OUT / "mh1_omat_pbe_au211_structures.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
frames = []
for lab, src, at, r in keep:
    at = at.copy()
    at.info.update(label=lab, source=src, E_ads_MH1=r["E_ads_MH1_omat_pbe_eV"], type=r["type"])
    frames.append(at)
write(OUT / "mh1_omat_pbe_au211_distinct.extxyz", frames, format="extxyz")
print(f"\n{len(keep)} distinct MH-1 structures for {len(labels)} Au(211) labels; wrote {OUT}")
