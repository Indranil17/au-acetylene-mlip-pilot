# %% 04  Rigid height scan of C2H2 over Au(111): interaction energy against height, per model
# Diagnostic added after 01 showed the models disagree on whether acetylene binds at all.
# No relaxation: the slab stays as built (a = 4.16 A, unrelaxed) and the molecule keeps its start
# geometry; only its height above the top Au layer changes. E_int(h) = E(slab + C2H2 at h)
# - E(slab) - E(C2H2), all three at these rigid geometries and with the same model, so a
# model that has no attraction shows E_int close to 0 or positive at every height, and
# relaxation paths play no role. Tier 1 only: no DFT, so nothing here is an error.
# Runs as one Jupyter cell or as `python scripts/04_height_scan.py`.

from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ase import Atoms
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
STARTS = HERE / "results" / "00_structures_v2" / "structures.extxyz"
LABELS = ["Au111_top_para", "Au111_bridge_para", "Au111_hcp_para"]
HEIGHTS = np.round(np.arange(1.8, 7.01, 0.2), 2)     # Angstrom, C2H2 centre above the top Au layer
OUTDIR = HERE / "results" / "03_height_scan"
COLOURS = {"mp0_medium": "#0072B2", "mpa0_medium": "#009E73", "mh1_omat_pbe": "#D55E00", "mh1_oc20": "#CC79A7"}
SHOW = [2.0, 2.4, 2.6, 3.0, 3.4, 4.0, 5.0, 6.0]
# --------------------------------------------------------------------------

from mace.calculators import MACECalculator

OUTDIR.mkdir(parents=True, exist_ok=True)
out_csv = OUTDIR / "height_scan.csv"
if out_csv.exists():
    raise SystemExit(f"{out_csv} exists; keep it and choose a new OUTDIR to rerun")
starts = {a.info["label"]: a for a in read(STARTS, index=":")}
rows = []
for name, (path, head) in MODELS.items():
    kw = {"head": head} if head else {}
    calc = MACECalculator(model_paths=str(path), device="cpu", default_dtype="float64", **kw)
    for label in LABELS:
        full = starts[label].copy()
        assert full.get_chemical_symbols()[-4:] == ["C", "C", "H", "H"], "adsorbate atoms are not last"
        n_slab = len(full) - 4
        slab = full[:n_slab]
        z_top = slab.positions[:, 2].max()
        mol0 = full[n_slab:]
        h0 = mol0.get_center_of_mass()[2] - z_top
        slab.calc = calc
        e_slab = slab.get_potential_energy()
        gas = Atoms(mol0.get_chemical_symbols(), positions=mol0.positions - mol0.positions.mean(axis=0) + 7.5,
                    cell=[15, 15, 15], pbc=False)
        gas.calc = calc
        e_gas = gas.get_potential_energy()
        for h in HEIGHTS:
            a = full.copy()
            a.positions[n_slab:, 2] += h - h0
            a.calc = calc
            e = a.get_potential_energy()
            dmin = float(np.min(np.linalg.norm(
                a.positions[n_slab:n_slab + 2][:, None, :] - slab.positions[None, :, :], axis=2)))
            rows.append(dict(model=name, label=label, height_A=float(h), E_int_eV=e - e_slab - e_gas, min_C_Au_A=dmin))
        print(f"[{name}] {label} done", flush=True)

with open(out_csv, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

import pandas as pd
df = pd.DataFrame(rows)
for label in LABELS:
    sub = df[df.label == label]
    tab = sub[np.isin(sub.height_A.round(1), SHOW)].pivot_table(index="height_A", columns="model", values="E_int_eV")[list(MODELS)]
    print(f"\n{label}: rigid interaction energy E_int(h) in eV (no relaxation, no D3)")
    print(tab.round(3).to_string())
    mins = sub.loc[sub.groupby("model").E_int_eV.idxmin()][["model", "height_A", "E_int_eV"]]
    print("scan minimum:", "; ".join(f"{r.model} {r.E_int_eV:.3f} eV at {r.height_A:.1f} A" for r in mins.itertuples()))

fig, axes = plt.subplots(1, len(LABELS), figsize=(4.4 * len(LABELS), 3.6), sharey=True)
for ax, label in zip(axes, LABELS):
    for name in MODELS:
        s = df[(df.label == label) & (df.model == name)]
        ax.plot(s.height_A, s.E_int_eV, color=COLOURS[name], label=name, lw=1.6)
    ax.axhline(0, color="0.7", lw=0.8)
    ax.set_title(label)
    ax.set_xlabel("height of C2H2 above top Au layer (A)")
    ax.set_ylim(-2.2, 1.5)
    ax.grid(color="0.92")
axes[0].set_ylabel("rigid E_int (eV), no relaxation")
axes[-1].legend(fontsize=7, frameon=False)
fig.suptitle("Tier 1 diagnostic: foundation models only, no DFT", fontsize=9)
fig.tight_layout()
fig.savefig(OUTDIR / "height_scan.png", dpi=200)
print(f"\nwrote {OUTDIR}")
