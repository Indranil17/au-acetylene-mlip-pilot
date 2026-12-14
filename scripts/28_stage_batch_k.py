# %% 28  Stage PBE RELAXATIONS of the OTHER four Au(211) + C2H2 structures (run codes b27 to b30). LOCAL files only.
# Why: Batch J (RESULTS section 13) relaxed s211_1, s211_2, s211_5, s211_6 in PBE; those four were chosen after seeing the single points. The
# four below complete the set of eight, so that the statement about PBE minima on Au(211) no longer rests on a post-hoc selection:
#   b27  s211_3  edge top, along edge (builder start)          MH-1 minimum -0.104 eV, PBE single point -0.145
#   b28  s211_4  edge top, across edge (builder start)         MH-1 minimum -0.152 eV, PBE single point -0.180
#   b29  s211_7  terrace top, para, physisorbed (builder)      closest C-Au 4.13 A, PBE single point -0.024
#   b30  s211_8  edge bridge, along edge, 2.9 A (builder)      intermediate, PBE single point -0.023
# Start geometry, fixed atoms, settings, job layout: identical to 26_stage_batch_j.py (start = the Batch G single point, 18 lowest Au fixed
# and equal to those of the clean slab r26b22, PBE, NO D3, BFGS, forc_conv_thr 1e-3 Ry/bohr, etot_conv_thr 1e-4 Ry, nstep 60, max_seconds
# 168000 in a 48 h time limit, 16 cores, -nk 4, k 7x6x1, 50/400 Ry, MV 0.01 Ry, dipole correction).
#
# RULES AND GATES: exactly those of the header of 26_stage_batch_j.py (G1, G2, R1 to R5, written 3 Dec 2026 before any Batch J output), UNCHANGED,
# implemented by 31_compare_batch_k.py (a derived copy of 27_compare_batch_j.py). Two things differ and are stated before any b27 to b30 output
# exists (written 4 Dec 2026, after Batch J, before these jobs are run):
#  PREDICTION replaces the conjecture band (the band -0.03 to -0.12 eV was NOT supported by Batch J, where the four gains were 0.009 to 0.024
#     eV): for each of the four structures |gain| <= 0.03 eV, gain = E_ads(PBE, relaxed) - E_ads(PBE, single point); otherwise "prediction
#     fails". For the physisorbed and intermediate structures s211_7 and s211_8 the molecule may move far in a flat PBE landscape: R3 then
#     reports "different structure" and the R1 comparison for it is marked, as the rule says.
#  COMBINED EIGHT (32_combine_au211_eight.py, written before any b27 to b30 output; uses Batch J and these four, only structures that passed G1 and
#     G2): C1 R1 verdict over all converged of the eight: "survives" if all read "agrees", else "does not survive for k of n" with the list;
#     C2 table of the eight gains and R3 outcomes; C3 ordering among the converged eight, pairs with an E_ads(PBE, relaxed) difference above 0.05
#     eV, wrong if a model's difference has the opposite sign (energies at the PBE geometries; for MH-1 omat_pbe also its own-minimum column),
#     counts only; C4 per model the signed mean error and range over the converged eight at the PBE geometries, with the reading words counted.
#  If a job stops unconverged its result stays PROVISIONAL and is left out of R1 to R4 and of C1 to C4; a continuation needs new staging and a go.
# Nothing is run from here. Runs as `python scripts/28_stage_batch_k.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
STAGE = HERE / "qe_inputs/r26y_b27b30"
SP_STAGE = HERE / "qe_inputs/r26y_b16b18"
B22_IN = HERE / "qe_inputs/r26y_b22" / "b22" / "c211_clean_c" / "pw.in"
B22_OUT = HERE / "qe_outputs" / "r26y_fetch8" / "b22" / "c211_clean_c" / "pw.out"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH, POOLS = 50, 400, (7, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG = 0.01, 1.0e-8, 0.05
NSTEP, FORC_THR, ETOT_THR, RELAX_MAX_SECONDS, TIME_LIMIT = 60, 1.0e-3, 1.0e-4, 168000, "48:00:00"      # 46.7 h inside 48 h
JOBS = [("b27", "s211_3", "b17"), ("b28", "s211_4", "b17"), ("b29", "s211_7", "b18"), ("b30", "s211_8", "b18")]
# --------------------------------------------------------------------------


def head(calc, name, slab, relax=False):
    c = ["&CONTROL", f"  calculation = '{calc}'", f"  prefix = '{name}'", "  outdir = './tmp'", "  pseudo_dir = '../pseudo'",
         "  tprnfor = .true.", "  disk_io = 'nowf'", "  verbosity = 'low'"]
    if slab:
        c += ["  tefield = .true.", "  dipfield = .true."]
    if relax:
        c += [f"  nstep = {NSTEP}", f"  forc_conv_thr = {FORC_THR:.1e}".replace("e-0", "d-"), f"  etot_conv_thr = {ETOT_THR:.1e}".replace("e-0", "d-"),
              f"  max_seconds = {RELAX_MAX_SECONDS}"]
    return c


def slab_input(atoms, name, fixed=None, relax=False):
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    z, L = atoms.positions[:, 2], atoms.cell[2, 2]
    emaxpos = (z.max() + L + z.min()) / 2.0 / L - EOPREG / 2.0
    assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
    c = head("relax" if relax else "scf", name, True, relax) + ["/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}",
         f"  ecutwfc = {ECUT}", f"  ecutrho = {ECUTRHO}", "  nspin = 1", "  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}",
         "  edir = 3", f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0"]
    c += ["/", "&ELECTRONS", f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3", "  electron_maxstep = 250", "  mixing_mode = 'local-TF'", "/"]
    if relax:
        c += ["&IONS", "  ion_dynamics = 'bfgs'", "/"]
    c += ["ATOMIC_SPECIES"] + [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"]
    c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) + ("   0 0 0" if fixed[k] else "   1 1 1") for k, a in enumerate(atoms)]
    c += ["K_POINTS automatic", f"  {KMESH[0]} {KMESH[1]} {KMESH[2]} 0 0 0"]
    return "\n".join(c) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)




if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")
# fixed atoms of the converged clean slab (positions as staged; they never move)
b22 = read(B22_IN, format="espresso-in")
fx22 = np.zeros(len(b22), dtype=bool)
for c in b22.constraints:
    fx22[c.index] = True
assert fx22.sum() == 18 and len(b22) == 36
ref_fixed = b22.positions[fx22]
b22_cell = np.array(b22.cell[:])
manifest = []
for job, sp, spjob in JOBS:
    at = read(SP_STAGE / spjob / sp / "pw.in", format="espresso-in")
    assert len(at) == 40 and at.get_chemical_symbols() == ["Au"] * 36 + ["C", "C", "H", "H"], "unexpected atoms in " + sp
    assert np.allclose(np.array(at.cell[:]), b22_cell, atol=1e-6), "cell differs from the clean slab"
    zAu = at.positions[:36, 2]
    order = np.argsort(zAu)
    assert zAu[order[18]] - zAu[order[17]] > 0.3, "no gap between the 18th and 19th Au in z"
    fixed = np.zeros(40, dtype=bool)
    fixed[order[:18]] = True
    # same atoms as the clean slab's fixed atoms: sorted position lists agree (both have their lowest Au at z = 2.0 A)
    a = at.positions[fixed]
    a = a[np.lexsort((a[:, 0], a[:, 1], a[:, 2]))]
    b = ref_fixed[np.lexsort((ref_fixed[:, 0], ref_fixed[:, 1], ref_fixed[:, 2]))]
    dmax = np.abs(a - b).max()
    print(f"{job} {sp}: fixed Au against the clean slab's fixed Au, largest coordinate difference {dmax:.2e} A")
    assert dmax < 1e-3, "fixed bottom Au differ from those of the clean slab"
    name = f"{sp}_r"
    write_lf(STAGE / job / name / "pw.in", slab_input(at, name, fixed=fixed, relax=True))
    manifest.append(dict(job=job, calc_dir=name, kind="relax", natoms=40, source=f"start = the Batch G single point {sp} ({spjob}/{sp}); PBE, no D3", sp_job=spjob, sp_dir=sp))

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
for f in sorted(STAGE.glob("*/*/pw.in")):
    t = f.read_text()
    n = read(f, format="espresso-in")
    print(f"{f.parent.parent.name} {f.parent.name:<10s} {len(n)} atoms, free flagged {t.count('1 1 1')}, fixed {t.count('0 0 0') - 1}, D3 lines {t.count('dftd3_version')}, calculation relax {t.count(chr(39) + 'relax' + chr(39))}, CR bytes {t.count(chr(13))}, max_seconds {RELAX_MAX_SECONDS}")
with open(HERE / "results" / "06_batchB" / "manifest_au211_relax_b27b30.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
print(f"staged under {STAGE}. Nothing was run.")
