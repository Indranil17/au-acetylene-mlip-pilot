# %% 10  Stage PBE RELAXATIONS from the models' bonded geometries (Au(111) + C2H2), LOCAL files only
# Why: Batch B (RESULTS_batchA_2026-12-02.md section 5) found PBE energies of -0.10 to -0.15 eV at the MP-0 and MPA-0
# bonded bridge and hcp geometries, lower than the -0.03 eV physisorbed minimum the Batch A relaxations ended in, with
# PBE forces of 0.3 to 0.6 eV/A left. This stages three PBE relaxations that start there, same settings as Batch A
# (50/400 Ry, k 6x6x1, MV smearing 0.01 Ry, dipole correction, no dispersion, bottom two layers fixed, BFGS 45 steps,
# 1e-3 Ry/bohr), one calculation per job, neutral run codes b5, b6, b7 under r26y/:
#   b5: MP-0 bridge   b6: MP-0 hcp   b7: MPA-0 bridge     (the top starts are repulsive in PBE, MPA-0 hcp = MPA-0 bridge)
# PBE references (relaxed clean slab and gas) already exist from Batch A. Nothing is run from here.
# Runs as one Jupyter cell or as `python scripts/10_stage_batch_c.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
RELAX = HERE / "results" / "01_relax"
STAGE = HERE / "qe_inputs/r26y_b5b7"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH, POOLS = 50, 400, (6, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG, Z_BOTTOM = 0.01, 1.0e-8, 0.05, 2.0
NSTEP, FORC_THR, ETOT_THR, RELAX_MAX_SECONDS = 45, 1.0e-3, 1.0e-4, 41000
TIME_LIMIT = "12:00:00"
JOBS = {"b5": ("mp0_medium", "Au111_bridge_para", "mp0_bridge"),
        "b6": ("mp0_medium", "Au111_hcp_para", "mp0_hcp"),
        "b7": ("mpa0_medium", "Au111_bridge_para", "mpa0_bridge")}
# --------------------------------------------------------------------------


def pw_input(atoms, name, fixed):
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    z, L = atoms.positions[:, 2], atoms.cell[2, 2]
    emaxpos = (z.max() + L + z.min()) / 2.0 / L - EOPREG / 2.0
    assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
    c = ["&CONTROL", "  calculation = 'relax'", f"  prefix = '{name}'", "  outdir = './tmp'", "  pseudo_dir = '../pseudo'",
         "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'", "  tefield = .true.", "  dipfield = .true.",
         f"  nstep = {NSTEP}", f"  forc_conv_thr = {FORC_THR:.1e}".replace("e-0", "d-"),
         f"  etot_conv_thr = {ETOT_THR:.1e}".replace("e-0", "d-"), f"  max_seconds = {RELAX_MAX_SECONDS}", "/",
         "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}", f"  ecutwfc = {ECUT}",
         f"  ecutrho = {ECUTRHO}", "  nspin = 1", "  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}",
         "  edir = 3", f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0", "/", "&ELECTRONS",
         f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3", "  electron_maxstep = 250",
         "  mixing_mode = 'local-TF'", "/", "&IONS", "  ion_dynamics = 'bfgs'", "/", "ATOMIC_SPECIES"]
    c += [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"]
    c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) + ("   0 0 0" if fixed[k] else "   1 1 1")
          for k, a in enumerate(atoms)]
    c += ["K_POINTS automatic", f"  {KMESH[0]} {KMESH[1]} {KMESH[2]} 0 0 0"]
    return "\n".join(c) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")
rows = []
for job, (model, label, name) in JOBS.items():
    a = [x for x in read(RELAX / model / "relaxed.extxyz", index=":") if x.info["label"] == label][0].copy()
    fixed = a.arrays["fixed"].astype(bool)
    assert len(a) == 40 and fixed.sum() == 18 and a.get_chemical_symbols()[-4:] == ["C", "C", "H", "H"]
    assert not fixed[-4:].any() and fixed[:36].sum() == 18
    a.translate([0.0, 0.0, Z_BOTTOM - a.positions[:, 2].min()])
    write_lf(STAGE / job / name / "pw.in", pw_input(a, name, fixed))
    rows.append(dict(job=job, calc_dir=name, model=model, label=label))

bad = []
for f in sorted(STAGE.glob("*/*/pw.in")):
    nl = None
    for line in f.read_text().splitlines():
        s = line.strip()
        if s.startswith("&"):
            nl = s[1:].lower()
        elif s == "/":
            nl = None
        elif nl and "=" in s and s.split("=")[0].strip().lower() not in pw_keys[nl]:
            bad.append((f.parent.parent.name, f.parent.name, nl, s.split("=")[0].strip()))
assert not bad, f"keywords in the wrong namelist: {bad}"
for f in sorted(STAGE.glob("*/*/pw.in")):
    n = read(f, format="espresso-in")
    print(f"{f.parent.parent.name} {f.parent.name:<12s} {len(n)} atoms, free coordinates flagged in the file: {f.read_text().count('1 1 1')}, fixed: {f.read_text().count('0 0 0')}")
print("keyword check passed for", len(list(STAGE.glob('*/*/pw.in'))), "inputs")
with open(HERE / "results" / "06_batchB" / "manifest_relax_b5b7.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(f"\nstaged under {STAGE}. Nothing was run.")
