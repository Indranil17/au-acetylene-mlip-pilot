# %% 29  Stage a k-POINT CONVERGENCE TEST for the Au(211) numbers (run codes b31 to b36). LOCAL files only.
# Why: every Au(211) number of this pilot (RESULTS sections 11 to 13) was computed with k = 7x6x1 (22 k points, spacing 0.125 and 0.119 1/A) and
# that mesh was never tested; it is a stated condition of every number. This test fixes the geometries and changes only the mesh.
# Geometries (PBE-relaxed, converged, fixed from here on): the clean Au(211) slab (r26b22), s211_2 (r26b24, bonded terrace top, strongly bound,
# -0.458 eV) and s211_6 (r26b26, edge bridge, the weakest, +0.006 eV): the last geometry of each pw.out, which equals the geometry of the last
# SCF (checked on r26b24: last position block = block before it, 0 A). Each at three Gamma-centred meshes (K_POINTS automatic n1 n2 1 0 0 0):
# 7x6x1 (CONTROL, reproduces the relaxation), 10x8x1 (spacing 0.087 and 0.090 1/A) and 13x11x1 (0.067 and 0.065 1/A). Everything else as in the
# relaxation inputs: scf, 50/400 Ry, MV 0.01 Ry, dipole correction with the SAME emaxpos as that relaxation's input, no D3, conv_thr 1e-8,
# 16 cores, -nk 4, mem 96 gb (more k points keep more wavefunctions in memory). Jobs: b31 clean (7x6 then 10x8), b32 clean (13x11), b33 s211_2 (7x6
# then 10x8), b34 s211_2 (13x11), b35 s211_6 (7x6 then 10x8), b36 s211_6 (13x11).
#
# RULES (written 4 Dec 2026 before any output of b31 to b36 exists; 30_compare_ktest.py must implement exactly these):
#  K1 control: the 7x6x1 energy of each structure equals the last energy of the relaxation it came from within 0.5 meV. If it does not, the cause is
#     looked for first; the comparisons between meshes stay valid because all three meshes share one geometry.
#  K2 E_ads(m) = E(slab + C2H2, m) - E(clean slab, m) - E_gas, with the PBE gas energy of Batch A (an isolated molecule, no k dependence), m the mesh.
#     Verdict per the two adsorbed structures together:
#       "7x6x1 adequate"  if |E_ads(13x11) - E_ads(7x6)| <= 0.010 eV and |E_ads(13x11) - E_ads(10x8)| <= 0.005 eV, for both structures;
#       "7x6x1 not adequate, 10x8 and 13x11 agree" if the second condition holds for both but the first fails for at least one: the shift
#           E_ads(13x11) - E_ads(7x6) is then reported per structure as the k correction of the geometry-fixed E_ads, and the denser values are
#           the converged ones (geometries are not recomputed);
#       "not converged within 13x11" otherwise (all differences reported, no further claim).
#     Reason for the numbers: 0.010 eV is a tenth of the 0.10 eV "agrees" line and about the size of the smallest relaxation gain of Batch J
#     (0.009 eV); the denser pair must agree within half of that.
#  K3 (informational, no new gate) the total-energy difference per structure between meshes, the effect on the R1 error of section 13
#     (MH-1 omat_pbe own minimum minus E_ads(PBE-relaxed), recomputed with the 13x11 E_ads) and whether any reading word changes.
#  The D3 part of E_ads is geometry-only (k independent), so a k correction applies equally to E_ads(PBE+D3). Only these three geometries and one
#  adsorbate pair are tested: a pass does not prove convergence for the other structures; a failure applies to all Au(211) numbers of this pilot.
# Nothing is run from here. Runs as `python scripts/29_stage_ktest.py`.

from pathlib import Path
import csv
import re

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
STAGE = HERE / "qe_inputs/r26y_b31b36"
CR = HERE / "qe_outputs"
SRC = {  # structure -> (final pw.out, the pw.in of the same relaxation (for emaxpos and cell), relaxation job)
    "c211_clean": (CR / "r26y_fetch8/b22/c211_clean_c/pw.out", HERE / "qe_inputs/r26y_b22/b22/c211_clean_c/pw.in", "b22"),
    "s211_2": (CR / "r26y_fetch9/b24/s211_2_r/pw.out", HERE / "qe_inputs/r26y_b23b26/b24/s211_2_r/pw.in", "b24"),
    "s211_6": (CR / "r26y_fetch9/b26/s211_6_r/pw.out", HERE / "qe_inputs/r26y_b23b26/b26/s211_6_r/pw.in", "b26"),
}
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, POOLS, EOPREG = 50, 400, 4, 0.05
DEGAUSS, CONV_THR = 0.01, 1.0e-8
MESHES = {"k7x6": (7, 6, 1), "k10x8": (10, 8, 1), "k13x11": (13, 11, 1)}
# job -> (structure, meshes in order, time limit)
JOBS = {"b31": ("c211_clean", ["k7x6", "k10x8"], "08:00:00"), "b32": ("c211_clean", ["k13x11"], "08:00:00"),
        "b33": ("s211_2", ["k7x6", "k10x8"], "08:00:00"), "b34": ("s211_2", ["k13x11"], "08:00:00"),
        "b35": ("s211_6", ["k7x6", "k10x8"], "08:00:00"), "b36": ("s211_6", ["k13x11"], "08:00:00")}
MEM = "96gb"
# --------------------------------------------------------------------------


def slab_input(atoms, name, emaxpos, kmesh):
    species = [s for s in PSEUDO if s in set(atoms.get_chemical_symbols())]
    z, L = atoms.positions[:, 2], atoms.cell[2, 2]
    assert emaxpos * L > z.max() + 1.0 and (emaxpos + EOPREG) * L < L + z.min() - 1.0, "saw-tooth not in vacuum"
    c = ["&CONTROL", "  calculation = 'scf'", f"  prefix = '{name}'", "  outdir = './tmp'", "  pseudo_dir = '../pseudo'", "  tprnfor = .true.",
         "  disk_io = 'nowf'", "  verbosity = 'low'", "  tefield = .true.", "  dipfield = .true.", "/", "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}",
         f"  ntyp = {len(species)}", f"  ecutwfc = {ECUT}", f"  ecutrho = {ECUTRHO}", "  nspin = 1", "  occupations = 'smearing'", "  smearing = 'mv'",
         f"  degauss = {DEGAUSS}", "  edir = 3", f"  emaxpos = {emaxpos:.4f}", f"  eopreg = {EOPREG}", "  eamp = 0.0"]
    c += ["/", "&ELECTRONS", f"  conv_thr = {CONV_THR:.1e}".replace("e-0", "d-"), "  mixing_beta = 0.3", "  electron_maxstep = 250", "  mixing_mode = 'local-TF'", "/"]
    c += ["ATOMIC_SPECIES"] + [f"  {s} {MASS[s]} {PSEUDO[s]}" for s in species]
    c += ["CELL_PARAMETERS angstrom"] + ["  " + " ".join(f"{x:16.10f}" for x in row) for row in atoms.cell[:]]
    c += ["ATOMIC_POSITIONS angstrom"]
    c += [f"  {a.symbol:2s} " + " ".join(f"{x:16.10f}" for x in a.position) for a in atoms]
    c += ["K_POINTS automatic", f"  {kmesh[0]} {kmesh[1]} {kmesh[2]} 0 0 0"]
    return "\n".join(c) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)




if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")
geo, emax = {}, {}
for st, (out, pin, rjob) in SRC.items():
    t = out.read_text(errors="replace")
    assert "bfgs converged" in t and "JOB DONE" in t, f"{st}: source relaxation is not a converged finished output"
    at = read(out, format="espresso-out", index=-1)
    ref_in = read(pin, format="espresso-in")
    n_au = 36
    assert at.get_chemical_symbols() == ref_in.get_chemical_symbols(), "species order differs from the relaxation input"
    assert np.allclose(np.array(at.cell[:]), np.array(ref_in.cell[:]), atol=1e-5), "cell differs from the relaxation input"
    assert len(at) in (36, 40) and at.get_chemical_symbols()[:n_au] == ["Au"] * n_au
    m = re.search(r"emaxpos\s*=\s*([\d.]+)", pin.read_text())
    geo[st], emax[st] = at, float(m.group(1))
    bang = float(re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)[-1])
    print(f"{st}: {len(at)} atoms from {rjob}, emaxpos {emax[st]}, last relaxation energy {bang:.8f} Ry")
manifest = []
for job, (st, meshes, wt) in JOBS.items():
    order = []
    for mk in meshes:
        name = f"{st}_{mk}"
        write_lf(STAGE / job / name / "pw.in", slab_input(geo[st], name, emax[st], MESHES[mk]))
        order.append(f"{name}:{POOLS}")
        manifest.append(dict(job=job, calc_dir=name, kind="scf_k", natoms=len(geo[st]), structure=st, mesh=mk, kmesh="x".join(map(str, MESHES[mk])),
                             source=f"final geometry of {SRC[st][2]}; PBE, no D3", relax_job=SRC[st][2]))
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
    st = f.parent.name.rsplit("_k", 1)[0]
    d = np.abs(n.positions - geo[st].positions).max()
    print(f"{f.parent.parent.name} {f.parent.name:<20s} {len(n)} atoms, K_POINTS {t.split('K_POINTS automatic')[1].split()[0:3]}, geometry equals source to {d:.1e} A, D3 lines {t.count('dftd3_version')}, scf {t.count(chr(39) + 'scf' + chr(39))}, CR bytes {t.count(chr(13))}")
with open(HERE / "results" / "06_batchB" / "manifest_au211_ktest_b31b36.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
print(f"staged under {STAGE}. Nothing was run.")
