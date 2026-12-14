# %% 25  Stage the CONTINUATION of the clean Au(211) PBE relaxation (r26b16 stopped at max_seconds), as run code b22. LOCAL files only
# Why: r26b16 ended on 3 Dec 2026 at 'Maximum CPU time exceeded' (max_seconds 41000) after 14 BFGS energies, NOT converged: total force
# 0.00547 Ry/bohr, largest free-atom force component 44.7 meV/A against the 25.7 meV/A limit. The clean slab is the reference of every
# Au(211) E_ads and 20_compare_batch_g.py (gate G-clean, fixed on 2 Dec before any output) returns no E_ads for an unconverged slab.
# Start geometry = the LAST ATOMIC_POSITIONS block of r26b16's pw.out, i.e. the geometry BFGS proposed after the 14th energy (the BFGS
# history is not carried over: a new run starts its Hessian from scratch). Cell, species order, fixed flags (18 bottom Au), cutoffs 50/400 Ry,
# k 7x6x1, MV 0.01 Ry, dipole correction, no D3, thresholds 1e-3 Ry/bohr and 1e-4 Ry, nstep 45: the same as r26b16. Only the run limits
# differ: max_seconds 82000 s and time limit 24:00:00 (r26b16 had 41000 s and 12 h and needed more).
# RULE (written on 3 Dec 2026 before any output of b22 exists): if b22 ends with 'bfgs converged' and a largest free-atom force component
# <= 25.7 meV/A, its final total energy is the clean Au(211) reference and 20_compare_batch_g.py is rerun with it (the script gets an
# optional CLEAN_PW setting; no rule inside it changes); if b22 stops again without converging, the Au(211) E_ads are reported only as
# PROVISIONAL (clean slab unconverged, with the remaining distance to the minimum estimated from the last steps), never as a formal
# result. A second start from the MH-1 relaxed slab (b21) was superseded by this one and never run.
# Nothing is run from here. Runs as `python scripts/25_stage_batch_i.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
STAGE = HERE / "qe_inputs/r26y_b22"
PW_OUT = HERE / "qe_outputs" / "r26y_fetch6" / "b16" / "c211_clean" / "pw.out"      # the finished, unconverged r26b16
PW_IN = HERE / "qe_inputs/r26y_b16b18" / "b16" / "c211_clean" / "pw.in"            # what r26b16 started from (cell, order, fixed flags)
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH, POOLS = 50, 400, (7, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG, Z_BOTTOM = 0.01, 1.0e-8, 0.05, 2.0
NSTEP, FORC_THR, ETOT_THR, RELAX_MAX_SECONDS = 45, 1.0e-3, 1.0e-4, 82000      # max_seconds 22.8 h inside a 24 h time limit
# --------------------------------------------------------------------------


def head(calc, name, slab, relax=False, d3=False):
    c = ["&CONTROL", f"  calculation = '{calc}'", f"  prefix = '{name}'", "  outdir = './tmp'", "  pseudo_dir = '../pseudo'",
         "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'"]
    if slab:
        c += ["  tefield = .true.", "  dipfield = .true."]
    if relax:
        c += [f"  nstep = {NSTEP}", f"  forc_conv_thr = {FORC_THR:.1e}".replace("e-0", "d-"), f"  etot_conv_thr = {ETOT_THR:.1e}".replace("e-0", "d-"),
              f"  max_seconds = {RELAX_MAX_SECONDS}"]
    return c


def slab_input(atoms, name, fixed=None, relax=False, d3=False):
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    z, L = atoms.positions[:, 2], atoms.cell[2, 2]
    emaxpos = (z.max() + L + z.min()) / 2.0 / L - EOPREG / 2.0
    assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
    c = head("relax" if relax else "scf", name, True, relax) + ["/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}",
         f"  ecutwfc = {ECUT}", f"  ecutrho = {ECUTRHO}", "  nspin = 1", "  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}",
         "  edir = 3", f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0"]
    if d3:
        c += ["  vdw_corr = 'grimme-d3'", "  dftd3_version = 4", "  dftd3_threebody = .false."]
    c += ["/", "&ELECTRONS", f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3", "  electron_maxstep = 250", "  mixing_mode = 'local-TF'", "/"]
    if relax:
        c += ["&IONS", "  ion_dynamics = 'bfgs'", "/"]
    c += ["ATOMIC_SPECIES"] + [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"]
    if fixed is None:
        c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) for a in atoms]
    else:
        c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) + ("   0 0 0" if fixed[k] else "   1 1 1") for k, a in enumerate(atoms)]
    c += ["K_POINTS automatic", f"  {KMESH[0]} {KMESH[1]} {KMESH[2]} 0 0 0"]
    return "\n".join(c) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)





def last_positions(pw_out):
    """Last ATOMIC_POSITIONS (angstrom) block of a QE output: list of (symbol, x, y, z, flags-or-None)."""
    lines = pw_out.read_text(errors="replace").splitlines()
    k = max(i for i, l in enumerate(lines) if l.startswith("ATOMIC_POSITIONS"))
    rows = []
    for l in lines[k + 1:]:
        p = l.split()
        if len(p) in (4, 7) and p[0] in PSEUDO:
            rows.append((p[0], float(p[1]), float(p[2]), float(p[3]), p[4:] if len(p) == 7 else None))
        else:
            break
    return rows


if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")
start = read(PW_IN, format="espresso-in")                       # cell, species order, constraints of r26b16
rows = last_positions(PW_OUT)
assert len(rows) == len(start) == 36, (len(rows), len(start))
assert [r[0] for r in rows] == start.get_chemical_symbols(), "species order differs from the b16 input"
new = start.copy()
new.positions = np.array([[r[1], r[2], r[3]] for r in rows])
fixed = np.zeros(len(start), dtype=bool)
for c in start.constraints:
    fixed[c.index] = True
assert fixed.sum() == 18
flags_out = [r[4] for r in rows]
if all(f is not None for f in flags_out):
    assert [f == ["0", "0", "0"] for f in flags_out] == fixed.tolist(), "fixed flags in the b16 output differ from its input"
last_img = read(PW_OUT, format="espresso-out", index=-1)       # geometry of the 14th energy (the one with known forces)
d = np.linalg.norm(new.positions - last_img.positions, axis=1)
print(f"proposed start vs geometry of the 14th energy: largest {d.max():.3f} A, rms {np.sqrt((d ** 2).mean()):.3f} A (fixed atoms must be 0: {d[fixed].max():.4f})")
assert d.max() < 0.3 and d[fixed].max() < 1e-4
write_lf(STAGE / "b22" / "c211_clean_c" / "pw.in", slab_input(new, "c211_clean_c", fixed=fixed, relax=True))
bad = []
for f in sorted(STAGE.glob("*/*/pw.in")):
    nl = None
    for line in f.read_text().splitlines():
        s = line.strip()
        if s.startswith("&"):
            nl = s[1:].lower()
        elif s == "/":
            nl = None
        elif nl and "=" in s and s.split("=")[0].strip().lower().split("(")[0] not in pw_keys[nl]:
            bad.append((nl, s))
assert not bad, bad
t = (STAGE / "b22" / "c211_clean_c" / "pw.in").read_text()
print(f"b22 c211_clean_c: {len(read(STAGE / 'b22' / 'c211_clean_c' / 'pw.in', format='espresso-in'))} atoms, free flagged {t.count('1 1 1')}, fixed {t.count('0 0 0') - 1}, D3 lines {t.count('dftd3_version')}, CR bytes {t.count(chr(13))}, max_seconds {RELAX_MAX_SECONDS}")
with open(HERE / "results" / "06_batchB" / "manifest_au211_clean_b22.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["job", "calc_dir", "kind", "natoms", "source"])
    w.writerow(["b22", "c211_clean_c", "clean_relax_continuation", 36, "last proposed geometry of r26b16 (unconverged)"])
print(f"staged under {STAGE}. Nothing was run.")
