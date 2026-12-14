# %% 06  Stage Batch A (Au(111) + C2H2, PBE) into qe_inputs/batchA/, LOCAL files only
# Six jobs, from the test-cell result (50/400 Ry converged; 4x4x1 k not converged for forces, so 6x6x1):
#   scan_top, scan_bridge, scan_hcp   rigid height scans of C2H2 over the unrelaxed Au(111) slab (same
#                                     geometry and height grid as 04_height_scan.py); scan_top also holds the
#                                     unrelaxed clean slab and the rigid gas-phase molecule (the references)
#   relax_top, relax_bridge, relax_hcp  PBE relaxations from the start structures (bottom half of the slab
#                                     fixed, as in the model relaxations); relax_top also relaxes the clean
#                                     slab, relax_bridge also relaxes C2H2 alone
# Nothing is run from here. Runs as one Jupyter cell or as `python scripts/06_stage_batch_a.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
STARTS = HERE / "results" / "00_structures_v2" / "structures.extxyz"
STAGE = HERE / "qe_inputs/batchA"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF",
          "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO = 50, 400
KMESH, POOLS = (6, 6, 1), 4
HEIGHTS = [2.2, 2.6, 3.0, 3.4, 4.0, 5.0]          # Angstrom, on the grid of 04_height_scan.py
SITES = {"top": "Au111_top_para", "bridge": "Au111_bridge_para", "hcp": "Au111_hcp_para"}
DEGAUSS, CONV_THR, EOPREG, Z_BOTTOM, GAS_BOX = 0.01, 1.0e-8, 0.05, 2.0, 15.0
NSTEP, FORC_THR, ETOT_THR = 45, 1.0e-3, 1.0e-4     # relaxations: 45 BFGS steps, 1e-3 Ry/bohr (25.7 meV/A)
RELAX_MAX_SECONDS = 41000                          # QE stops itself cleanly before the 12 h time limit
# --------------------------------------------------------------------------


def pw_input(atoms, name, slab, calc="scf", fixed=None):
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    relax = calc == "relax"
    c = ["&CONTROL", f"  calculation = '{calc}'", f"  prefix = '{name}'", "  outdir = './tmp'",
         "  pseudo_dir = '../pseudo'", "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'"]
    if slab:
        c += ["  tefield = .true.", "  dipfield = .true."]
    if relax:
        c += [f"  nstep = {NSTEP}", f"  forc_conv_thr = {FORC_THR:.1e}".replace("e-0", "d-"),
              f"  etot_conv_thr = {ETOT_THR:.1e}".replace("e-0", "d-"), f"  max_seconds = {RELAX_MAX_SECONDS}"]
    c += ["/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}",
          f"  ecutwfc = {ECUT}", f"  ecutrho = {ECUTRHO}", "  nspin = 1"]
    if slab:
        z = atoms.positions[:, 2]
        L = atoms.cell[2, 2]
        emaxpos = (z.max() + L + z.min()) / 2.0 / L - EOPREG / 2.0
        assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
        c += ["  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}", "  edir = 3",
              f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0"]
    else:
        c += ["  occupations = 'fixed'"]
    c += ["/", "&ELECTRONS", f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3",
          "  electron_maxstep = 250"]
    if slab:
        c += ["  mixing_mode = 'local-TF'"]
    c += ["/"]
    if relax:
        c += ["&IONS", "  ion_dynamics = 'bfgs'", "/"]
    c += ["ATOMIC_SPECIES"] + [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"]
    for k, a in enumerate(atoms):
        flag = ""
        if relax and fixed is not None:
            flag = "   0 0 0" if fixed[k] else "   1 1 1"
        c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) + flag]
    c += ["K_POINTS automatic", f"  {KMESH[0]} {KMESH[1]} {KMESH[2]} 0 0 0"] if slab else ["K_POINTS gamma"]
    return "\n".join(c) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


starts = {a.info["label"]: a for a in read(STARTS, index=":")}
if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")


def slab_shifted(atoms):
    a = atoms.copy()
    a.translate([0.0, 0.0, Z_BOTTOM - a.positions[:, 2].min()])
    return a


def gas_from(atoms):
    mol = atoms[-4:]
    g = mol.copy()
    g.set_cell([GAS_BOX] * 3)
    g.set_pbc(False)
    g.center()
    return g


jobs = {j: [] for j in ("scan_top", "scan_bridge", "scan_hcp", "relax_top", "relax_bridge", "relax_hcp")}
manifest = []


def add(job, calc_dir, atoms, slab, calc="scf", fixed=None, **meta):
    write_lf(STAGE / job / calc_dir / "pw.in", pw_input(atoms, calc_dir, slab, calc, fixed))
    jobs[job].append((calc_dir, POOLS if slab else 1))
    manifest.append(dict(job=job, calc_dir=calc_dir, type=calc, natoms=len(atoms), slab=slab, **meta))


clean0 = slab_shifted(starts["Au111_clean"])
add("scan_top", "clean_unrelaxed_k6", clean0, True, site="-", height="-")
add("scan_top", "gas_rigid", gas_from(starts["Au111_top_para"]), False, site="-", height="-")
for site, label in SITES.items():
    full = starts[label]
    n_slab = len(full) - 4
    assert full.get_chemical_symbols()[-4:] == ["C", "C", "H", "H"]
    z_top = full.positions[:n_slab, 2].max()
    h0 = full[n_slab:].get_center_of_mass()[2] - z_top
    for h in HEIGHTS:
        a = full.copy()
        a.positions[n_slab:, 2] += h - h0
        a = slab_shifted(a)
        add(f"scan_{site}", f"{site}_h{h:.1f}", a, True, site=site, height=h)
    fixed = full.arrays["fixed"].astype(bool)
    add(f"relax_{site}", f"relax_{site}", slab_shifted(full), True, calc="relax", fixed=fixed, site=site, height="relax")
add("relax_top", "relax_clean", slab_shifted(starts["Au111_clean"]), True, calc="relax",
    fixed=starts["Au111_clean"].arrays["fixed"].astype(bool), site="-", height="relax")
add("relax_bridge", "relax_gas", gas_from(starts["Au111_top_para"]), False, calc="relax",
    fixed=np.zeros(4, dtype=bool), site="-", height="relax")

# keyword check against ASE's table of QE 7.x keywords per namelist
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





with open(STAGE / "manifest.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
for job, items in jobs.items():
    print(f"{job:<13s} {len(items):2d} calculations: {', '.join(d for d, _ in items)}")
print(f"\nstaged under {STAGE}. Nothing was run.")
