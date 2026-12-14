# %% 22  Stage PBE+D3 single points (QE) at the seven interior images of the MH-1 NEB path (Au(111) bridge, physisorbed -> bonded), LOCAL files only
# The images come from 21_neb_mh1.py (results/13_neb/neb_mh1_images.extxyz, image 0 = PBE-relaxed physisorbed, image 8 = PBE-relaxed
# bonded, images 1 to 7 interior). Image 0 and image 8 already have PBE energies (Batch A, Batch C) and image 0 has PBE+D3 (Batch D).
# Same PBE settings as Batch A, D3(BJ, no three-body) added after the SCF as in Batch D (the PBE part is separable and was validated).
# Neutral run codes b19 (images 1 to 4) and b20 (images 5 to 7) under r26y/, calculation folders f1 ... f7. Nothing is run from here.
# Runs as `python scripts/22_stage_batch_f.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
STAGE = HERE / "qe_inputs/r26y_b19b20"
IMAGES = HERE / "results" / "13_neb" / "neb_mh1_images.extxyz"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH, POOLS = 50, 400, (6, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG, Z_BOTTOM = 0.01, 1.0e-8, 0.05, 2.0
TIME_LIMIT = "6:00:00"
JOBS = {"b19": [1, 2, 3, 4], "b20": [5, 6, 7]}
# --------------------------------------------------------------------------


def pw_input(atoms, name):
    slab = len(atoms) > 4
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    c = ["&CONTROL", "  calculation = 'scf'", f"  prefix = '{name}'", "  outdir = './tmp'", "  pseudo_dir = '../pseudo'",
         "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'"]
    if slab:
        c += ["  tefield = .true.", "  dipfield = .true."]
    c += ["/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}", f"  ecutwfc = {ECUT}",
          f"  ecutrho = {ECUTRHO}", "  nspin = 1"]
    if slab:
        z, L = atoms.positions[:, 2], atoms.cell[2, 2]
        emaxpos = (z.max() + L + z.min()) / 2.0 / L - EOPREG / 2.0
        assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
        c += ["  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}", "  edir = 3",
              f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0"]
    else:
        c += ["  occupations = 'fixed'"]
    c += ["  vdw_corr = 'grimme-d3'", "  dftd3_version = 4", "  dftd3_threebody = .false.", "/", "&ELECTRONS",
          f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3", "  electron_maxstep = 250"]
    if slab:
        c += ["  mixing_mode = 'local-TF'"]
    c += ["/", "ATOMIC_SPECIES"] + [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"] + [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) for a in atoms]
    c += ["K_POINTS automatic", f"  {KMESH[0]} {KMESH[1]} {KMESH[2]} 0 0 0"] if slab else ["K_POINTS gamma"]
    return "\n".join(c) + "\n"



def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")
imgs = read(IMAGES, index=":")
assert len(imgs) == 9 and all(len(a) == 40 for a in imgs)
manifest = []
for job, idx in JOBS.items():
    for k in idx:
        a = imgs[k].copy()
        a.translate([0.0, 0.0, Z_BOTTOM - a.positions[:, 2].min()])
        write_lf(STAGE / job / f"f{k}" / "pw.in", pw_input(a, f"f{k}"))
        manifest.append(dict(job=job, calc_dir=f"f{k}", image=k, natoms=len(a)))
    order = " ".join(f"f{k}:{POOLS}" for k in idx)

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
    t = f.read_text()
    print(f"{f.parent.parent.name} {f.parent.name:<4s} {len(read(f, format='espresso-in'))} atoms, D3 lines {t.count('dftd3_version')}, CR bytes {t.count(chr(13))}")
print("keyword check passed for", len(list(STAGE.glob('*/*/pw.in'))), "inputs")
with open(HERE / "results" / "06_batchB" / "manifest_neb_b19b20.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
print(f"\nstaged under {STAGE}. Nothing was run.")
