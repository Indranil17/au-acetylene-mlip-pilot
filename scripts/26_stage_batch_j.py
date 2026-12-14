# %% 26  Stage PBE RELAXATIONS of four Au(211) + C2H2 structures (run codes b23 to b26). LOCAL files only.
# Why: the eight Au(211) E_ads of Batch G (RESULTS section 12) are PBE single points at MH-1 omat_pbe geometries, not PBE minima. On
# Au(111) the PBE relaxation from model geometries lowered E_ads by 0.05 to 0.09 eV (section 6), so the Au(211) PBE values may be too
# high and MH-1's error too small. Four structures were chosen on 3 Dec 2026 AFTER seeing the single-point results (stated, not hidden):
#   b23  s211_1  terrace top, perpendicular (MP-0 start)      most bound in PBE (-0.552 eV single point)
#   b24  s211_2  terrace top, para (MP-0 start)               second most bound (-0.448)
#   b25  s211_5  edge-terrace bridge, para (builder start)    a bonded edge structure (-0.191)
#   b26  s211_6  edge bridge across edge (MP-0 start)         the only point PBE does not bind (+0.030) and the structure through which
#                                                              every misordered pair of MP-0 and MPA-0 runs
# Start geometry = the geometry of the single point (the pw.in of r26b17 / r26b18), same cell, same species order; the 18 lowest Au are fixed
# at their positions (checked below to be the same atoms and positions as the fixed atoms of the clean slab r26b22). Settings as the single
# points EXCEPT: calculation = 'relax' (BFGS, forc_conv_thr 1e-3 Ry/bohr, etot_conv_thr 1e-4 Ry, as every relaxation of this pilot),
# NO dispersion correction (PBE), nstep 60 (45 before) and max_seconds 168000 inside a 48 h time limit (run limits, not criteria). 16 cores,
# -nk 4, k 7x6x1 (22 points; convergence untested), 50/400 Ry, MV 0.01 Ry, dipole correction, one job per structure.
#
# RULES AND GATES (written on 3 Dec 2026 before any output of b23 to b26 exists; 27_compare_batch_j.py must implement exactly these):
#  Reference energies: clean Au(211) = r26b22 final energy (PBE relaxed, converged), gas = Batch A PBE gas, as in section 12.
#  E_ads(PBE, relaxed) = E(final of the relaxation) - E(clean) - E(gas).   gain = E_ads(PBE, relaxed) - E_ads(PBE, single point).
#  G1 (reproduction) the FIRST energy of each relaxation equals the PBE part of the Batch G single point (total minus the printed D3 term,
#     RESULTS section 12) within 1 meV. If it fails, nothing of that structure is interpreted until the cause is found.
#  G2 (convergence) 'bfgs converged' and the largest free-atom force component (C, H and the 18 free Au) <= 25.7 meV/A, and the 18 fixed
#     Au did not move (< 1e-4 A). A structure that fails G2 is reported as PROVISIONAL (last energy, last force) and is left out of R1 to R4.
#  R1 (does MH-1 omat_pbe's agreement survive PBE relaxation?) error = E_ads(MH-1 own minimum, as in Batch G) - E_ads(PBE, relaxed), per
#     converged structure, words as before: "agrees" |error| <= 0.10 eV, "overbinds" <= -0.25, "underbinds" >= +0.25, else "intermediate".
#     Verdict: "survives" if all converged structures read "agrees"; otherwise "does not survive for k of n" with the list.
#  R2 the four models' energies at the PBE-relaxed geometries (slab + C2H2 at that geometry, the b22 clean slab, the PBE gas): error = model
#     minus E_ads(PBE, relaxed), same words, per model and structure.
#  R3 structure retention per structure: the PBE-relaxed structure is "the same minimum" if the rms displacement of the four adsorbate atoms
#     from the MH-1 structure is <= 0.30 A AND the closest C-Au distance changed by <= 0.15 A AND the type (bonded < 2.8 A, physisorbed >= 3.0 A,
#     else intermediate) is unchanged; otherwise "different structure" (then R1 compares MH-1's minimum with another PBE minimum: reported,
#     marked).
#  R4 ordering among the converged structures: pairs whose E_ads(PBE, relaxed) differ by more than 0.05 eV; a model's pair is wrong if its
#     difference has the opposite sign (energies at the PBE geometries; for MH-1 also the own-minimum column). Counts only, at most 6 pairs.
#  R5 PBE+D3 with D3 NOT relaxed: E_ads(PBE, relaxed) + dD3, dD3 = D3(slab + C2H2 at the PBE geometry) - D3(clean b22 geometry) - D3(gas), all
#     torch-dftd (BJ, PBE, no three-body), which reproduced QE's D3 to 0.016 meV on the eight single points; QE D3 is not run on these.
#  CONJECTURE stated before the results (to be tested, not assumed): the gain of each structure lies between -0.03 and -0.12 eV, by analogy
#     with Au(111); a gain below -0.15 eV or above -0.01 eV means the analogy does not hold. No claim about a PBE GLOBAL minimum is made
#     whatever the result: one start per structure, one slab, one cell, k untested.
#  If a job stops unconverged (max_seconds or nstep), its result stays PROVISIONAL and a continuation needs a new staging and a new go.
# Nothing is run from here. Runs as `python scripts/26_stage_batch_j.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
STAGE = HERE / "qe_inputs/r26y_b23b26"
SP_STAGE = HERE / "qe_inputs/r26y_b16b18"
B22_IN = HERE / "qe_inputs/r26y_b22" / "b22" / "c211_clean_c" / "pw.in"
B22_OUT = HERE / "qe_outputs" / "r26y_fetch8" / "b22" / "c211_clean_c" / "pw.out"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH, POOLS = 50, 400, (7, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG = 0.01, 1.0e-8, 0.05
NSTEP, FORC_THR, ETOT_THR, RELAX_MAX_SECONDS, TIME_LIMIT = 60, 1.0e-3, 1.0e-4, 168000, "48:00:00"      # 46.7 h inside 48 h
JOBS = [("b23", "s211_1", "b17"), ("b24", "s211_2", "b17"), ("b25", "s211_5", "b18"), ("b26", "s211_6", "b18")]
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
with open(HERE / "results" / "06_batchB" / "manifest_au211_relax_b23b26.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
print(f"staged under {STAGE}. Nothing was run.")
