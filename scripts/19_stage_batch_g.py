# %% 19  Stage Au(211) + C2H2 PBE(+D3) single points at MH-1 structures, the clean Au(211) PBE relaxation, and a PBE bulk Au lattice constant scan. LOCAL files only
# Why: (1) the pilot's site question needs undercoordinated sites; MH-1 omat_pbe finds bonded Au(211) structures with E_ads from
# -0.10 to -0.52 eV (18_au211_mh1_starts.py), (2) the lattice constant a = 4.16 A used for every slab was an assumed PBE value
# that Tier 2 was meant to check with a bulk calculation (README), done here with seven small QE bulk runs.
# Jobs (neutral run codes under r26y/):
#   b16: bulk_a4.10 ... bulk_a4.22 (PBE bulk Au, 7 runs, a minute or two each), then c211_clean (PBE relaxation of the clean Au(211) slab
#        from the Tier 1 builder structure, bottom 2 layers fixed, same settings as the Au(111) relaxations, NO dispersion, this is the PBE reference)
#   b17: s211_1 ... s211_4   PBE+D3 single points (the PBE part is separable, validated in Batch D) at MH-1 omat_pbe structures
#   b18: s211_5 ... s211_8
#     s211_1  terrace_top_perp,  from the MP-0 start, E_ads(MH-1) -0.520   (the same structure comes from three labels)
#     s211_2  terrace_top_para,  from the MP-0 start, -0.474               (the same structure comes from two labels)
#     s211_3  edge_top_alongedge, builder start, -0.104
#     s211_4  edge_top_acrossedge, builder start, -0.152
#     s211_5  edge_terrace_bridge_para, builder start, -0.166
#     s211_6  edge_bridge_acrossedge, MP-0 start, +0.057
#     s211_7  terrace_top_para, builder start, -0.024 (physisorbed, 4.1 A)
#     s211_8  edge_bridge_alongedge, builder start, -0.034 (intermediate, 2.9 A)
# Settings as for Au(111) (50/400 Ry, MV smearing 0.01 Ry, dipole correction along z, local-TF mixing, conv_thr 1e-8) except the k mesh
# 7x6x1 for the 7.205 x 8.825 A cell (spacing 0.125 and 0.119 1/A against 0.137 for 6x6x1 on Au(111); not yet converged-tested, a
# stated condition). The gas reference is the Batch A PBE gas. Nothing is run from here. Runs as `python scripts/19_stage_batch_g.py`.

from pathlib import Path
import csv

import numpy as np
from ase.io import read
from ase.io.espresso_namelist.keys import pw_keys

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
STAGE = HERE / "qe_inputs/r26y_b16b18"
STRUCT = HERE / "results" / "00_structures_v2" / "structures.extxyz"
DISTINCT = HERE / "results" / "11_au211" / "mh1_omat_pbe_au211_distinct.extxyz"
PSEUDO = {"Au": "Au.pbe-n-kjpaw_psl.1.0.0.UPF", "C": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "H": "H.pbe-kjpaw_psl.1.0.0.UPF"}
MASS = {"Au": 196.96657, "C": 12.011, "H": 1.008}
ECUT, ECUTRHO, KMESH, POOLS = 50, 400, (7, 6, 1), 4
DEGAUSS, CONV_THR, EOPREG, Z_BOTTOM = 0.01, 1.0e-8, 0.05, 2.0
NSTEP, FORC_THR, ETOT_THR, RELAX_MAX_SECONDS = 45, 1.0e-3, 1.0e-4, 41000
BULK_A = [4.10, 4.12, 4.14, 4.16, 4.18, 4.20, 4.22]
BULK_K = 14
SPS = [("s211_1", "Au211_terrace_top_perp", "MP0_start"), ("s211_2", "Au211_terrace_top_para", "MP0_start"),
       ("s211_3", "Au211_edge_top_alongedge", "builder_start"), ("s211_4", "Au211_edge_top_acrossedge", "builder_start"),
       ("s211_5", "Au211_edge_terrace_bridge_para", "builder_start"), ("s211_6", "Au211_edge_bridge_acrossedge", "MP0_start"),
       ("s211_7", "Au211_terrace_top_para", "builder_start"), ("s211_8", "Au211_edge_bridge_alongedge", "builder_start")]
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


def bulk_input(a, name):
    celldm = a / 0.529177210903
    return "\n".join(["&CONTROL", "  calculation = 'scf'", f"  prefix = '{name}'", "  outdir = './tmp'", "  pseudo_dir = '../pseudo'", "  tstress = .true.",
                      "  disk_io = 'nowf'", "/", "&SYSTEM", "  ibrav = 2", f"  celldm(1) = {celldm:.8f}", "  nat = 1", "  ntyp = 1", f"  ecutwfc = {ECUT}",
                      f"  ecutrho = {ECUTRHO}", "  occupations = 'smearing'", "  smearing = 'mv'", f"  degauss = {DEGAUSS}", "/", "&ELECTRONS", "  conv_thr = 1.0d-10", "/",
                      "ATOMIC_SPECIES", f"  Au {MASS['Au']} {PSEUDO['Au']}", "ATOMIC_POSITIONS crystal", "  Au 0.0 0.0 0.0", "K_POINTS automatic",
                      f"  {BULK_K} {BULK_K} {BULK_K} 0 0 0"]) + "\n"


def write_lf(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)




if STAGE.exists():
    raise SystemExit(f"{STAGE} exists; keep it and choose a new STAGE to rewrite")
manifest = []
# b16: bulk scan and the clean slab relaxation
clean = [a for a in read(STRUCT, index=":") if a.info["label"] == "Au211_clean"][0].copy()
fixed = clean.arrays["fixed"].astype(bool)
assert len(clean) == 36 and fixed.sum() == 18
clean.translate([0.0, 0.0, Z_BOTTOM - clean.positions[:, 2].min()])
order16 = []
for a in BULK_A:
    n = f"bulk_a{a:.2f}"
    write_lf(STAGE / "b16" / n / "pw.in", bulk_input(a, n))
    order16.append(f"{n}:{POOLS}")
    manifest.append(dict(job="b16", calc_dir=n, kind="bulk", natoms=1, source=f"a = {a:.2f}"))
write_lf(STAGE / "b16" / "c211_clean" / "pw.in", slab_input(clean, "c211_clean", fixed=fixed, relax=True))
order16.append(f"c211_clean:{POOLS}")
manifest.append(dict(job="b16", calc_dir="c211_clean", kind="clean_relax", natoms=36, source="Tier 1 builder structure Au211_clean"))
# b17, b18: single points at MH-1 structures
frames = read(DISTINCT, index=":")
look = {(f.info["label"], f.info["source"]): f for f in frames}
for job, group in (("b17", SPS[:4]), ("b18", SPS[4:])):
    for name, lab, src in group:
        a = look[(lab, src)].copy()
        assert len(a) == 40 and a.get_chemical_symbols()[-4:] == ["C", "C", "H", "H"]
        a.translate([0.0, 0.0, Z_BOTTOM - a.positions[:, 2].min()])
        write_lf(STAGE / job / name / "pw.in", slab_input(a, name, d3=True))
        manifest.append(dict(job=job, calc_dir=name, kind="single_point", natoms=40, source=f"{lab} {src} E_ads(MH-1) {a.info['E_ads_MH1']}"))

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
            bad.append((f.parent.parent.name, f.parent.name, nl, s.split("=")[0].strip()))
assert not bad, f"keywords in the wrong namelist: {bad}"
for f in sorted(STAGE.glob("*/*/pw.in")):
    t = f.read_text()
    if "ibrav = 2" in t:
        continue
    n = read(f, format="espresso-in")
    print(f"{f.parent.parent.name} {f.parent.name:<12s} {len(n)} atoms, free flagged {t.count('1 1 1')}, fixed {t.count('0 0 0') - 1}, D3 lines {t.count('dftd3_version')}, CR bytes {t.count(chr(13))}")
print("keyword check passed for", len(list(STAGE.glob('*/*/pw.in'))), "inputs")
with open(HERE / "results" / "06_batchB" / "manifest_au211_b16b18.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
    w.writeheader()
    w.writerows(manifest)
print(f"\nstaged under {STAGE}. Nothing was run.")
