# %% 03  Stage the Quantum ESPRESSO test cell (Tier 2 pre-flight), LOCAL files only
# Writes qe_inputs/v2/<calc>/pw.in. Nothing is run from here. The test answers four things before
# any batch: how long an SCF takes on the Au slab (cores, memory), whether the PAW
# files run, how much the energies and forces move between 50/400 and 60/480 Ry,
# and between 4x4x1 and 6x6x1 k points. Geometry: the MP-0 relaxed Au(111) with
# acetylene (top, para), the clean slab, and C2H2 alone, rigidly shifted in z only.
# Runs as one Jupyter cell or as `python scripts/03_stage_qe_test.py`.

from pathlib import Path

import numpy as np
from ase.io import read

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
SRC = HERE / "results" / "01_relax" / "mp0_medium" / "relaxed.extxyz"
# v1 failed: tefield and dipfield were written in &SYSTEM.
STAGE = HERE / "qe_inputs/v2"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF",
          "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ADS, CLEAN, GAS = "Au111_top_para", "Au111_clean", "C2H2_gas"
# folder, structure, ecutwfc, ecutrho (Ry), k mesh (None: Gamma only, molecule), pools for pw.x
CALCS = [
    ("ads_e50_k4", ADS, 50, 400, (4, 4, 1), 4),
    ("gas_e50", GAS, 50, 400, None, 1),
    ("clean_e50_k4", CLEAN, 50, 400, (4, 4, 1), 4),
    ("ads_e60_k4", ADS, 60, 480, (4, 4, 1), 4),
    ("clean_e60_k4", CLEAN, 60, 480, (4, 4, 1), 4),
    ("gas_e60", GAS, 60, 480, None, 1),
    ("ads_e50_k6", ADS, 50, 400, (6, 6, 1), 4),
]
DEGAUSS = 0.01        # Ry, Marzari-Vanderbilt smearing for the metal
CONV_THR = 1.0e-8     # Ry
EOPREG = 0.05         # width of the saw-tooth drop of the dipole correction, fraction of c
Z_BOTTOM = 2.0        # Angstrom, lowest atom after the rigid shift (all vacuum is above)
GAS_BOX = 15.0        # Angstrom, cubic box for C2H2 alone
# --------------------------------------------------------------------------


def pw_input(atoms, name, ecut, ecutrho, kmesh, slab):
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    lines = ["&CONTROL", "  calculation = 'scf'", f"  prefix = '{name}'", "  outdir = './tmp'",
             "  pseudo_dir = '../pseudo'", "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'"]
    if slab:                       # tefield and dipfield are CONTROL keywords (v1 had them in SYSTEM: pw.x stopped)
        lines += ["  tefield = .true.", "  dipfield = .true."]
    lines += ["/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}",
              f"  ecutwfc = {ecut}", f"  ecutrho = {ecutrho}", "  nspin = 1"]
    if slab:
        z = atoms.positions[:, 2]
        L = atoms.cell[2, 2]
        centre = (z.max() + L + z.min()) / 2.0 / L          # middle of the vacuum, crystal coordinate
        emaxpos = centre - EOPREG / 2.0
        lo, hi = emaxpos * L, (emaxpos + EOPREG) * L
        assert lo > z.max() + 1.0 and hi < L + z.min() - 1.0, "saw-tooth drop is not inside the vacuum"
        lines += ["  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}",
                  "  edir = 3", f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0"]
    else:
        lines += ["  occupations = 'fixed'"]
    lines += ["/", "&ELECTRONS", f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"),
              "  mixing_beta = 0.3", "  electron_maxstep = 250"]
    if slab:
        lines += ["  mixing_mode = 'local-TF'"]
    lines += ["/", "ATOMIC_SPECIES"]
    lines += [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    lines += ["CELL_PARAMETERS angstrom"]
    lines += ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    lines += ["ATOMIC_POSITIONS angstrom"]
    lines += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) for a in atoms]
    if kmesh is None:
        lines += ["K_POINTS gamma"]
    else:
        lines += ["K_POINTS automatic", f"  {kmesh[0]} {kmesh[1]} {kmesh[2]} 0 0 0"]
    return "\n".join(lines) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:      # LF only: CRLF crashed pw.x in the Bremen run
        fh.write(text)


frames = {a.info["label"]: a for a in read(SRC, index=":")}
test = STAGE / "test_cell"
if (test / "ads_e50_k4" / "pw.in").exists():
    raise SystemExit(f"{test} already staged; keep it and choose a new STAGE to rewrite")
for folder, label, ecut, ecutrho, kmesh, nk in CALCS:
    a = frames[label].copy()
    slab = kmesh is not None
    if slab:
        a.translate([0.0, 0.0, Z_BOTTOM - a.positions[:, 2].min()])     # rigid shift in z only
    else:
        a.set_cell([GAS_BOX] * 3)
        a.center()
    write_lf(test / folder / "pw.in", pw_input(a, folder, ecut, ecutrho, kmesh, slab))
    z = a.positions[:, 2]
    n_el = sum({"Au": 11, "C": 4, "H": 1}[s] for s in a.get_chemical_symbols())
    print(f"{folder:<14s} {label:<15s} {len(a):3d} atoms, {n_el} valence electrons, cutoffs {ecut}/{ecutrho} Ry, "
          f"k {kmesh}, c = {a.cell[2, 2]:.2f} A, z from {z.min():.2f} to {z.max():.2f} A")

# Check every keyword against ASE's table of QE 7.x keywords per namelist (what v1 lacked)
from ase.io.espresso_namelist.keys import pw_keys
bad = []
for f in sorted(test.glob("*/pw.in")):
    namelist = None
    for line in f.read_text().splitlines():
        s = line.strip()
        if s.startswith("&"):
            namelist = s[1:].lower()
        elif s == "/":
            namelist = None
        elif namelist and "=" in s:
            key = s.split("=")[0].strip().lower()
            if key not in pw_keys[namelist]:
                bad.append((f.parent.name, namelist, key))
assert not bad, f"keywords in the wrong namelist: {bad}"
print("keyword check passed: every keyword sits in its correct namelist (ASE table, QE 7.x)")


print(f"\nstaged under {test}. Nothing was run.")
