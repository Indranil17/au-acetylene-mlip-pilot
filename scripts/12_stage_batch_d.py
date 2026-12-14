# %% 12  Stage PBE+D3(BJ) single points (QE) at existing geometries, LOCAL files only
# Question: how much does dispersion change the adsorption picture of Au(111) + C2H2 in the Batch A and Batch B results?
# D3 in QE is added after the SCF (it does not change the density), so each calculation also reproduces the PBE energy
# already known; that is used as a reproducibility check. Eleven calculations, same PBE settings as Batch A plus
#   vdw_corr = 'grimme-d3', dftd3_version = 4 (BJ damping), dftd3_threebody = .false.
# Geometries (nothing is relaxed again):
#   gas, clean       PBE-relaxed C2H2 and clean slab (Batch A, the references)
#   a_top, a_bridge, a_hcp    PBE-relaxed physisorbed slab + C2H2 (Batch A relaxations)
#   mp0_top/bridge/hcp, mpa0_top/bridge/hcp   model-relaxed bonded geometries (Batch B inputs, exact)
# Three jobs with neutral run codes b8, b9, b10 under r26y/. Nothing is run from here.
# Runs as one Jupyter cell or as `python scripts/12_stage_batch_d.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
A = HERE / "qe_outputs" / "batchA_fetch3"
B_STAGE = HERE / "qe_inputs/r26y_b3b4"
STAGE = HERE / "qe_inputs/r26y_b8b10"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH, POOLS = 50, 400, (6, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG = 0.01, 1.0e-8, 0.05
TIME_LIMIT = "6:00:00"
GEOM = {
    "gas":       lambda: read(A / "relax_bridge/relax_gas/pw.out", format="espresso-out", index=-1),
    "clean":     lambda: read(A / "relax_top/relax_clean/pw.out", format="espresso-out", index=-1),
    "a_top":     lambda: read(A / "relax_top/relax_top/pw.out", format="espresso-out", index=-1),
    "a_bridge":  lambda: read(A / "relax_bridge/relax_bridge/pw.out", format="espresso-out", index=-1),
    "a_hcp":     lambda: read(A / "relax_hcp/relax_hcp/pw.out", format="espresso-out", index=-1),
    **{f"{m}_{s}": (lambda m=m, s=s, j=j: read(B_STAGE / j / f"{m}_{s}" / "pw.in", format="espresso-in"))
       for m, j in (("mp0", "b3"), ("mpa0", "b4")) for s in ("top", "bridge", "hcp")},
}
JOBS = {"b8": ["gas", "clean", "a_top", "a_bridge"],
        "b9": ["a_hcp", "mp0_top", "mp0_bridge", "mp0_hcp"],
        "b10": ["mpa0_top", "mpa0_bridge", "mpa0_hcp"]}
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
manifest = []
for job, names in JOBS.items():
    for name in names:
        a = GEOM[name]()
        assert len(a) in (4, 36, 40), (name, len(a))
        write_lf(STAGE / job / name / "pw.in", pw_input(a, name))
        manifest.append(dict(job=job, calc_dir=name, natoms=len(a)))
    order = " ".join(f"{n}:{1 if n == 'gas' else POOLS}" for n in names)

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
print("keyword check passed for", len(list(STAGE.glob('*/*/pw.in'))), "inputs (including vdw_corr, dftd3_version, dftd3_threebody)")
with open(HERE / "results" / "06_batchB" / "manifest_d3_b8b10.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
for job, names in JOBS.items():
    print(job, ", ".join(names))
print(f"\nstaged under {STAGE}. Nothing was run.")
