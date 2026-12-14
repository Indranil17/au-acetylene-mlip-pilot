# %% 08  Stage PBE single points at the models' OWN relaxed minima (Au(111) + C2H2), LOCAL files only
# Question (RESULTS_batchA_2026-12-02.md section 2): MP-0 and MPA-0 relax to deep minima (0.5 to 1.5 eV) that PBE
# does not have at its own geometry. Are those minima spurious? Only top for MP-0 was checked (test cell, +0.48 eV
# in PBE where MP-0 gives -0.54 eV). This stages six PBE scf calculations, same settings as Batch A (50/400 Ry, k 6x6x1,
# MV smearing 0.01 Ry, dipole correction, no dispersion), at the model-relaxed geometries of
#   MP-0:  top, bridge, hcp      (top repeats the test-cell geometry as a reproducibility check)
#   MPA-0: top, bridge, hcp
# into two jobs of three calculations each (neutral run codes b3 and b4, folder r26y/). Only z is shifted (bottom layer
# to 2 A, as in Batch A). Nothing is run from here. Runs as one Jupyter cell or as `python scripts/08_stage_batch_b.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
RELAX = HERE / "results" / "01_relax"
ADS_CSV = HERE / "results" / "02_tables" / "adsorption_all.csv"
TEST_PWIN = HERE / "qe_inputs/v2" / "test_cell" / "ads_e50_k6" / "pw.in"
STAGE = HERE / "qe_inputs/r26y_b3b4"
MANIFEST = HERE / "results" / "06_batchB" / "manifest.csv"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF",
          "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO = 50, 400
KMESH, POOLS = (6, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG, Z_BOTTOM = 0.01, 1.0e-8, 0.05, 2.0
JOBS = {"b3": ("mp0_medium", "mp0"), "b4": ("mpa0_medium", "mpa0")}     # job -> (model folder, short name)
SITES = ["top", "bridge", "hcp"]
TIME_LIMIT = "8:00:00"                                                    # Batch A scan points took 27 to 60 min each
# --------------------------------------------------------------------------


def pw_input(atoms, name):
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    c = ["&CONTROL", "  calculation = 'scf'", f"  prefix = '{name}'", "  outdir = './tmp'",
         "  pseudo_dir = '../pseudo'", "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'",
         "  tefield = .true.", "  dipfield = .true.", "/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}",
         f"  ntyp = {len(species)}", f"  ecutwfc = {ECUT}", f"  ecutrho = {ECUTRHO}", "  nspin = 1"]
    z = atoms.positions[:, 2]
    L = atoms.cell[2, 2]
    emaxpos = (z.max() + L + z.min()) / 2.0 / L - EOPREG / 2.0
    assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
    c += ["  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}", "  edir = 3",
          f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0", "/", "&ELECTRONS",
          f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3", "  electron_maxstep = 250",
          "  mixing_mode = 'local-TF'", "/", "ATOMIC_SPECIES"]
    c += [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"]
    c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) for a in atoms]
    c += ["K_POINTS automatic", f"  {KMESH[0]} {KMESH[1]} {KMESH[2]} 0 0 0"]
    return "\n".join(c) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")
ads = {(r["model"], r["label"]): r for r in csv.DictReader(open(ADS_CSV))}

manifest, jobs = [], {j: [] for j in JOBS}
for job, (model, short) in JOBS.items():
    imgs = {a.info["label"]: a for a in read(RELAX / model / "relaxed.extxyz", index=":")}
    for site in SITES:
        label = f"Au111_{site}_para"
        a = imgs[label].copy()
        assert a.get_chemical_symbols()[-4:] == ["C", "C", "H", "H"] and len(a) == 40
        a.translate([0.0, 0.0, Z_BOTTOM - a.positions[:, 2].min()])
        name = f"{short}_{site}"
        write_lf(STAGE / job / name / "pw.in", pw_input(a, name))
        jobs[job].append((name, POOLS))
        r = ads[(model, label)]
        manifest.append(dict(job=job, calc_dir=name, model=model, site=site, label=label,
                             E_ads_model_eV=r["E_ads_eV"], model_converged=r["converged"], site_kept=r["site_kept"],
                             n_au_contact=r["n_au_contact"], min_C_Au_A=r["min_C_Au"], CC_A=r["CC_dist"]))

# reproducibility check: the MP-0 top input equals the geometry already run in the test cell (up to a z shift)
t = read(TEST_PWIN, format="espresso-in")
n = read(STAGE / "b3" / "mp0_top" / "pw.in", format="espresso-in")
d = n.positions - t.positions
print(f"MP-0 top: staged geometry against the test-cell geometry, largest xy difference {np.abs(d[:, :2]).max():.2e} A, "
      f"largest z difference after removing a rigid shift {np.abs(d[:, 2] - d[:, 2].mean()).max():.2e} A")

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
print("keyword check passed for", len(list(STAGE.glob('*/*/pw.in'))), "inputs")


MANIFEST.parent.mkdir(parents=True, exist_ok=True)
with open(MANIFEST, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
for row in manifest:
    print(f"{row['job']} {row['calc_dir']:<12s} model E_ads {row['E_ads_model_eV']:>8s} eV  Au contacts {row['n_au_contact']}  "
          f"C-Au {row['min_C_Au_A']} A  C-C {row['CC_A']} A  site kept {row['site_kept']}")
print(f"\nstaged under {STAGE}. Nothing was run.")
