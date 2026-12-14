# %% 16  Stage PBE+D3(BJ) RELAXATIONS (QE) of the two PBE bonded structures, two physisorbed structures and the references, LOCAL files only
# Why: Batch D added D3 at geometries that were NOT relaxed with D3, so "bonded against physisorbed with dispersion" and
# "model + D3 against PBE + D3" are not yet answered at D3 minima. Here every geometry starts from its PBE-relaxed structure and
# relaxes with PBE+D3 forces (QE's D3 forces were checked: they equal torch-dftd's to 0.5 meV/A on the MP-0 bridge geometry).
# Same settings as Batch A and C (50/400 Ry, k 6x6x1, MV smearing 0.01 Ry, dipole correction, bottom two layers fixed as in the
# PBE run each one starts from, BFGS 45 steps, 1e-3 Ry/bohr, cell fixed at the PBE value) plus
#   vdw_corr = 'grimme-d3', dftd3_version = 4 (BJ), dftd3_threebody = .false.
# Neutral run codes b11 to b15 under r26y/:
#   b11: d3_gas, d3_clean        (the two references, relaxed with D3)
#   b12: d3_bonded_bridge        start: Batch C final geometry of r26b5   (the MP-0 and MPA-0 bridge starts end in the same structure)
#   b13: d3_bonded_hcp           start: Batch C final geometry of r26b6
#   b14: d3_phys_top             start: Batch A PBE-relaxed physisorbed top
#   b15: d3_phys_bridge          start: Batch A PBE-relaxed physisorbed bridge
# The first SCF of each relaxation IS the PBE+D3 single point at the PBE-relaxed geometry (a check on the torch-dftd estimate of
# 14_d3_at_relaxed_bonded.py for b12 and b13, and on Batch D for b14, b15 and the references). Nothing is run from here.
# Runs as `python scripts/16_stage_batch_e.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CR = HERE / "qe_outputs"
STAGE = HERE / "qe_inputs/r26y_b11b15"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH = 50, 400, (6, 6, 1)
DEGAUSS, CONV_THR, EOPREG = 0.01, 1.0e-8, 0.05
NSTEP, FORC_THR, ETOT_THR, RELAX_MAX_SECONDS = 45, 1.0e-3, 1.0e-4, 41000
TIME_LIMIT = "12:00:00"
# name: (final geometry of the PBE run, the pw.in of that PBE run (for the fixed-atom flags), pools)
SRC = {
    "d3_gas": (CR / "batchA_fetch3/relax_bridge/relax_gas/pw.out", HERE / "qe_inputs/batchA/relax_bridge/relax_gas/pw.in", 1),
    "d3_clean": (CR / "batchA_fetch3/relax_top/relax_clean/pw.out", HERE / "qe_inputs/batchA/relax_top/relax_clean/pw.in", 4),
    "d3_bonded_bridge": (CR / "r26y_fetch3/b5/mp0_bridge/pw.out", HERE / "qe_inputs/r26y_b5b7/b5/mp0_bridge/pw.in", 4),
    "d3_bonded_hcp": (CR / "r26y_fetch3/b6/mp0_hcp/pw.out", HERE / "qe_inputs/r26y_b5b7/b6/mp0_hcp/pw.in", 4),
    "d3_phys_top": (CR / "batchA_fetch3/relax_top/relax_top/pw.out", HERE / "qe_inputs/batchA/relax_top/relax_top/pw.in", 4),
    "d3_phys_bridge": (CR / "batchA_fetch3/relax_bridge/relax_bridge/pw.out", HERE / "qe_inputs/batchA/relax_bridge/relax_bridge/pw.in", 4),
}
JOBS = {"b11": ["d3_gas", "d3_clean"], "b12": ["d3_bonded_bridge"], "b13": ["d3_bonded_hcp"], "b14": ["d3_phys_top"], "b15": ["d3_phys_bridge"]}
# --------------------------------------------------------------------------


def fixed_flags(pw_in, nat):
    lines = pw_in.read_text().splitlines()
    i = [k for k, s in enumerate(lines) if s.strip().upper().startswith("ATOMIC_POSITIONS")][0]
    rows = [s.split() for s in lines[i + 1:i + 1 + nat]]
    assert len(rows) == nat
    return [r[-3:] == ["0", "0", "0"] for r in rows], [r[0] for r in rows]


def pw_input(atoms, name, fixed):
    slab = len(atoms) > 4
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    c = ["&CONTROL", "  calculation = 'relax'", f"  prefix = '{name}'", "  outdir = './tmp'", "  pseudo_dir = '../pseudo'",
         "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'"]
    if slab:
        c += ["  tefield = .true.", "  dipfield = .true."]
    c += [f"  nstep = {NSTEP}", f"  forc_conv_thr = {FORC_THR:.1e}".replace("e-0", "d-"),
          f"  etot_conv_thr = {ETOT_THR:.1e}".replace("e-0", "d-"), f"  max_seconds = {RELAX_MAX_SECONDS}", "/",
          "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}", f"  ecutwfc = {ECUT}", f"  ecutrho = {ECUTRHO}", "  nspin = 1"]
    if slab:
        z, L = atoms.positions[:, 2], atoms.cell[2, 2]
        emaxpos = (z.max() + L + z.min()) / 2.0 / L - EOPREG / 2.0
        assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
        c += ["  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}", "  edir = 3", f"  emaxpos = {emaxpos:.4f}",
              f"  eopreg = {EOPREG}", "  eamp = 0.0"]
    else:
        c += ["  occupations = 'fixed'"]
    c += ["  vdw_corr = 'grimme-d3'", "  dftd3_version = 4", "  dftd3_threebody = .false.", "/", "&ELECTRONS",
          f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3", "  electron_maxstep = 250"]
    if slab:
        c += ["  mixing_mode = 'local-TF'"]
    c += ["/", "&IONS", "  ion_dynamics = 'bfgs'", "/", "ATOMIC_SPECIES"] + [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"]
    c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) + ("   0 0 0" if fixed[k] else "   1 1 1") for k, a in enumerate(atoms)]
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
        out, pw_in, pools = SRC[name]
        txt = out.read_text(errors="replace")
        assert "JOB DONE" in txt and ("bfgs converged" in txt or "End of BFGS" in txt), f"{out} is not a converged relaxation"
        a = read(out, format="espresso-out", index=-1)
        fixed, sym = fixed_flags(pw_in, len(a))
        assert sym == a.get_chemical_symbols(), f"{name}: atom order differs between the PBE input and the output"
        assert len(a) in (4, 36, 40), (name, len(a))
        assert (sum(fixed) == 0) if len(a) == 4 else (sum(fixed) == 18 and not any(fixed[36:])), (name, sum(fixed))
        write_lf(STAGE / job / name / "pw.in", pw_input(a, name, fixed))
        manifest.append(dict(job=job, calc_dir=name, natoms=len(a), source=str(out.relative_to(HERE)), n_fixed=sum(fixed), pools=pools))
    order = " ".join(f"{n}:{SRC[n][2]}" for n in names)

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
    n = read(f, format="espresso-in")
    print(f"{f.parent.parent.name} {f.parent.name:<18s} {len(n)} atoms, free flagged {t.count('1 1 1')}, fixed {t.count('0 0 0')}, "
          f"D3 lines {t.count('grimme-d3') + t.count('dftd3_version') + t.count('dftd3_threebody')}, CR bytes {t.count(chr(13))}")
print("keyword check passed for", len(list(STAGE.glob('*/*/pw.in'))), "inputs")
with open(HERE / "results" / "06_batchB" / "manifest_d3_relax_b11b15.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
print(f"\nstaged under {STAGE}. Nothing was run.")
