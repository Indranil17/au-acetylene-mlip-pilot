# %% check_report  Independent recomputation of every number quoted in the report (the pilot report)
# Written 7 Dec 2026, after all QE jobs had finished and before the report text existed. Purpose: the report quotes numbers that were
# produced by compare scripts (07 ... 32) and checked only for bookkeeping (check_batch_*.py, which read the QE outputs through ASE).
# Two gaps were left open in RESULTS: (g) the MACE model energies of Batch J and K were never re-evaluated by a second script, and
# (h) no single script covered everything the report quotes. This script closes both by a DIFFERENT ROUTE:
#   - QE outputs are read with plain regular expressions (no ASE reader, no compare script): energies in Ry, final ATOMIC_POSITIONS
#     block, last force block, printed D3 term; inputs (cell, species, fixed-atom flags, k mesh) from pw.in;
#   - geometries are built by hand (ase.Atoms from those arrays) before they go to a MACE model; closest C-Au by an explicit loop over
#     27 periodic images; constants from scipy (CODATA), not from the repository;
#   - the four models are loaded and evaluated afresh; the stored MH-1 minima are re-evaluated (energy and forces) and compared with the
#     tables; atom-order and rigid-shift invariance are tested; one E_ads is recomputed by hand from three numbers typed in below;
#   - every derived quantity the report uses (errors, offset-free spread, pair errors, pair counts at three margins, k-point shifts,
#     barriers, PBE+D3 energies) is recomputed and compared with the stored CSV or JSON tables of the compare scripts;
#   - sensitivity tests a referee would ask for: model-own reference slabs instead of PBE-geometry references; pair counts at other margins.
# What this does NOT test: whether PBE or the models are right, whether the QE inputs were sensible, whether MACE evaluations are correct
# (the same library is used; only the hand-off to it is independent). Writes results/18_report_check/ (report_numbers.json and CSVs).
# Runs as `python -I checks/check_report.py`. Exit code 1 if any check fails.

from pathlib import Path
import csv
import itertools
import json
import re

import numpy as np
from ase import Atoms
from ase.io import read as ase_read      # only for the stored MH-1 extxyz structures, never for QE files
from scipy import constants

HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CR = HERE / "qe_outputs"
OUT = HERE / "results" / "18_report_check"
CACHE = Path.home() / ".cache" / "mace"
OUT.mkdir(parents=True, exist_ok=True)

RY = constants.physical_constants["Rydberg constant times hc in eV"][0]          # eV per Ry (CODATA)
BOHR = constants.physical_constants["Bohr radius"][0] * 1e10                     # Angstrom
F_LIMIT = 1e-3 * RY / BOHR * 1000                                                # forc_conv_thr 1e-3 Ry/bohr in meV/A (25.71)
READ_AGREE, READ_OVER = 0.10, 0.25                                               # reading words of the compare scripts
passed = failed = 0
files_parsed = set()
R = {}                                                                           # everything the report may quote


def check(ok, text):
    global passed, failed
    passed += bool(ok)
    failed += (not ok)
    print(("PASS  " if ok else "FAIL  ") + text)


def word(e):
    return "agrees" if abs(e) <= READ_AGREE else ("overbinds" if e <= -READ_OVER else ("underbinds" if e >= READ_OVER else "intermediate"))


# ----------------------------------------------------------------------------- raw parsers (regular expressions only)
def parse_out(path):
    p = Path(path)
    files_parsed.add(str(p))
    t = p.read_text(errors="replace")
    nat = int(re.search(r"number of atoms/cell\s+=\s+(\d+)", t).group(1))
    d = dict(text=t, nat=nat)
    d["en"] = [float(x) for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)]
    d["d3"] = [float(x) for x in re.findall(r"^\s+DFT-D3 Dispersion\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)]
    d["done"] = "JOB DONE" in t
    d["bfgs"] = "bfgs converged" in t
    d["error"] = "%%%%%%%%%%" in t
    blocks = [m.end() for m in re.finditer(r"ATOMIC_POSITIONS \(angstrom\)\n", t)]
    if blocks:
        lines = t[blocks[-1]:].splitlines()[:nat]
        d["sym"] = [l.split()[0] for l in lines]
        d["pos"] = np.array([[float(x) for x in l.split()[1:4]] for l in lines])
    fb = [m.end() for m in re.finditer(r"Forces acting on atoms \(cartesian axes, Ry/au\):", t)]
    if fb:
        f = re.findall(r"atom\s+\d+\s+type\s+\d+\s+force =\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", t[fb[-1]:])[:nat]
        d["force"] = np.array([[float(x) for x in row] for row in f])             # Ry/bohr
    return d


def parse_in(path):
    p = Path(path)
    files_parsed.add(str(p))
    t = p.read_text()
    nat = int(re.search(r"nat\s*=\s*(\d+)", t).group(1))
    c = re.search(r"CELL_PARAMETERS angstrom\n(.+)\n(.+)\n(.+)\n", t)
    cell = np.array([[float(x) for x in c.group(i).split()] for i in (1, 2, 3)])
    a = re.search(r"ATOMIC_POSITIONS angstrom\n", t)
    lines = t[a.end():].splitlines()[:nat]
    flags = np.array([[int(x) for x in l.split()[4:7]] if len(l.split()) >= 7 else [1, 1, 1] for l in lines])
    k = re.search(r"K_POINTS automatic\n\s*(\d+)\s+(\d+)\s+(\d+)", t)
    return dict(cell=cell, sym=[l.split()[0] for l in lines], pos=np.array([[float(x) for x in l.split()[1:4]] for l in lines]),
                flags=flags, k=tuple(int(k.group(i)) for i in (1, 2, 3)) if k else None, text=t)


def atoms(sym, pos, cell):
    return Atoms(symbols=sym, positions=pos, cell=cell, pbc=True)


def closest_c_au(sym, pos, cell):
    s = np.array(sym)
    c, au = pos[s == "C"], pos[s == "Au"]
    best = 1e9
    for n in itertools.product((-1, 0, 1), repeat=3):
        shift = np.array(n) @ cell
        best = min(best, np.linalg.norm(c[:, None, :] - (au[None, :, :] + shift), axis=2).min())
    return float(best)


def kind(d):
    return "bonded" if d < 2.8 else ("physisorbed" if d >= 3.0 else "intermediate")


def eads(es, ec, eg):
    return (es - ec - eg) * RY


# ----------------------------------------------------------------------------- models
from mace.calculators import MACECalculator  # noqa: E402

MODEL_FILES = {"mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None), "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
               "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"), "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe")}
CALC = {m: MACECalculator(model_paths=str(p), device="cpu", default_dtype="float64", **({"head": h} if h else {})) for m, (p, h) in MODEL_FILES.items()}
MODELS = list(MODEL_FILES)


def emod(m, at):
    b = at.copy()
    b.calc = CALC[m]
    return float(b.get_potential_energy())


def fmod(m, at):
    b = at.copy()
    b.calc = CALC[m]
    return b.get_forces()


# ============================================================================= 0. constants and a hand calculation
print("== 0. constants, hand calculation")
check(abs(RY - 13.605693122994) < 1e-9 and abs(BOHR - 0.529177210903) < 1e-9, f"Ry {RY:.9f} eV and bohr {BOHR:.9f} A from scipy equal the CODATA 2018 values")
check(abs(F_LIMIT - 25.7104) < 0.001, f"the QE force limit 1e-3 Ry/bohr is {F_LIMIT:.3f} meV/A (the text says 25.7)")
# three numbers typed from `grep '^!'` / 'Final energy' of the raw files on 7 Dec 2026 (relaxed s211_2, clean r26b22, gas Batch A), arithmetic by hand:
# (-27943.5953405870 + 27904.50757188 + 39.05412237) = -0.03364634 Ry; x 13.605693123 eV/Ry = -0.45778 eV
HAND = -0.45778
hand = (-27943.5953405870 - (-27904.50757188) - (-39.05412237)) * 13.605693123
check(abs(hand - HAND) < 2e-5, f"hand calculation of E_ads(s211_2, PBE relaxed) = {hand:.5f} eV agrees with the by-eye value {HAND}")

# ============================================================================= 1. Au(211): eight structures
print("== 1. Au(211), eight structures")
FR = {"s211_1": ("r26y_fetch9/b23/s211_1_r", "r26y_fetch6/b17/s211_1"), "s211_2": ("r26y_fetch9/b24/s211_2_r", "r26y_fetch6/b17/s211_2"),
      "s211_3": ("r26y_fetch10/b27/s211_3_r", "r26y_fetch6/b17/s211_3"), "s211_4": ("r26y_fetch10/b28/s211_4_r", "r26y_fetch6/b17/s211_4"),
      "s211_5": ("r26y_fetch9/b25/s211_5_r", "r26y_fetch6/b18/s211_5"), "s211_6": ("r26y_fetch9/b26/s211_6_r", "r26y_fetch6/b18/s211_6"),
      "s211_7": ("r26y_fetch10/b29/s211_7_r", "r26y_fetch6/b18/s211_7"), "s211_8": ("r26y_fetch10/b30/s211_8_r", "r26y_fetch6/b18/s211_8")}
SRC = {"s211_1": ("Au211_terrace_top_perp", "MP0_start"), "s211_2": ("Au211_terrace_top_para", "MP0_start"), "s211_3": ("Au211_edge_top_alongedge", "builder_start"),
       "s211_4": ("Au211_edge_top_acrossedge", "builder_start"), "s211_5": ("Au211_edge_terrace_bridge_para", "builder_start"),
       "s211_6": ("Au211_edge_bridge_acrossedge", "MP0_start"), "s211_7": ("Au211_terrace_top_para", "builder_start"),
       "s211_8": ("Au211_edge_bridge_alongedge", "builder_start")}
NAMES = list(FR)
A = CR / "batchA_fetch3"
clean211 = parse_out(CR / "r26y_fetch8/b22/c211_clean_c/pw.out")
clean211_in = parse_in(CR / "r26y_fetch8/b22/c211_clean_c/pw.in")
gas = parse_out(A / "relax_bridge/relax_gas/pw.out")
gas_in = parse_in(A / "relax_bridge/relax_gas/pw.in")
check(clean211["done"] and clean211["bfgs"] and not clean211["error"], "clean Au(211) r26b22: JOB DONE, bfgs converged, no error block")
fmax_clean = float(np.abs(clean211["force"][clean211_in["flags"][:, 2] == 1]).max() * RY / BOHR * 1000)
check(fmax_clean <= F_LIMIT, f"clean Au(211): largest free-atom force component {fmax_clean:.2f} meV/A <= {F_LIMIT:.2f}")
check(gas["done"] and not gas["error"], "gas C2H2 (Batch A): JOB DONE, no error block")
ec211, eg = clean211["en"][-1], gas["en"][-1]
clean_at = atoms(clean211["sym"], clean211["pos"], clean211_in["cell"])
gas_at = atoms(gas["sym"], gas["pos"], gas_in["cell"])
R["refs"] = dict(E_clean_Au211_Ry=ec211, E_gas_Ry=eg, fmax_clean_meV_A=round(fmax_clean, 2), bulk_note="a0 not recomputed here (section 12 of RESULTS)")

tab = {}
for n in NAMES:
    rd, sd = CR / FR[n][0], CR / FR[n][1]
    o, i = parse_out(rd / "pw.out"), parse_in(rd / "pw.in")
    so = parse_out(sd / "pw.out")
    row = {}
    check(o["done"] and o["bfgs"] and not o["error"], f"{n}: relaxation JOB DONE, bfgs converged, no error block, {len(o['en'])} energies")
    free = i["flags"][:, 2] == 1
    fixed = ~free
    moved = float(np.abs(o["pos"][fixed] - i["pos"][fixed]).max())
    fmax = float(np.abs(o["force"][free]).max() * RY / BOHR * 1000)
    check(fixed.sum() == 18 and moved < 1e-4, f"{n}: 18 fixed Au, largest movement of a fixed atom {moved:.1e} A")
    check(fmax <= F_LIMIT, f"{n}: largest free-atom force component {fmax:.2f} meV/A <= {F_LIMIT:.2f}")
    check(o["sym"] == i["sym"] and o["sym"][-4:] == ["C", "C", "H", "H"], f"{n}: species order of output equals input, last four atoms are C C H H")
    sp = so["en"][-1] - so["d3"][-1]                                          # PBE part of the Batch G single point (QE printed D3 term)
    g1 = (o["en"][0] - sp) * RY * 1000
    check(abs(g1) < 0.05, f"{n}: first relaxation energy equals the PBE part of its single point to {g1:+.4f} meV")
    sp_in = parse_in(sd / "pw.in")
    check(np.abs(sp_in["pos"] - i["pos"]).max() < 1e-6 and o["sym"] == sp_in["sym"], f"{n}: relaxation starts from the single-point geometry (largest difference {np.abs(sp_in['pos'] - i['pos']).max():.1e} A)")
    e_rel, e_sp = eads(o["en"][-1], ec211, eg), eads(sp, ec211, eg)
    d0, d1 = closest_c_au(i["sym"], i["pos"], i["cell"]), closest_c_au(o["sym"], o["pos"], i["cell"])
    rms = float(np.sqrt(((o["pos"][-4:] - i["pos"][-4:]) ** 2).sum(axis=1).mean()))
    row.update(E_ads_PBE_relaxed=e_rel, E_ads_PBE_single_point=e_sp, gain=e_rel - e_sp, CAu_before=d0, CAu_after=d1, type_before=kind(d0), type_after=kind(d1),
               ads_rms=rms, n_energies=len(o["en"]), fmax_meV_A=fmax, geometry=(o["sym"], o["pos"], i["cell"]))
    tab[n] = row

# compare with the tables written by the compare scripts
csv8 = {r["calc"]: r for r in csv.DictReader(open(HERE / "results/17_au211_eight/au211_eight_relaxed.csv"))}
rel_b = {r["calc"]: r for r in list(csv.DictReader(open(HERE / "results/13_batchJ/au211_relaxed.csv"))) + list(csv.DictReader(open(HERE / "results/15_batchK/au211_relaxed.csv")))}
for n in NAMES:
    t, c, rb = tab[n], csv8[n], rel_b[n]
    check(abs(t["E_ads_PBE_relaxed"] - float(c["E_ads_PBE_relaxed_eV"])) < 2e-4, f"{n}: E_ads(PBE, relaxed) {t['E_ads_PBE_relaxed']:+.4f} equals the table {float(c['E_ads_PBE_relaxed_eV']):+.4f} eV")
    check(abs(t["E_ads_PBE_single_point"] - float(c["E_ads_PBE_single_point_eV"])) < 2e-4, f"{n}: E_ads(PBE, single point) {t['E_ads_PBE_single_point']:+.4f} equals the table {float(c['E_ads_PBE_single_point_eV']):+.4f} eV")
    check(abs(t["gain"] - float(c["gain_eV"])) < 3e-4, f"{n}: gain {t['gain']:+.4f} equals the table {float(c['gain_eV']):+.4f} eV")
    check(abs(t["CAu_before"] - float(rb["closest_C_Au_before_A"])) < 2e-3 and abs(t["CAu_after"] - float(rb["closest_C_Au_after_A"])) < 2e-3 and abs(t["ads_rms"] - float(rb["adsorbate_rms_A"])) < 2e-3,
          f"{n}: closest C-Au {t['CAu_before']:.3f} to {t['CAu_after']:.3f} A and adsorbate rms {t['ads_rms']:.3f} A equal the table")
    check(t["type_after"] == rb["type_after"] and (t["ads_rms"] <= 0.30 and abs(t["CAu_after"] - t["CAu_before"]) <= 0.15 and t["type_after"] == t["type_before"]) == (c["R3"] == "the same minimum"),
          f"{n}: type after {t['type_after']}, structure retention reading '{c['R3']}' recomputed")

# MH-1 own minimum: stored structures, evaluated afresh
print("-- MH-1 omat_pbe at its own stored minima")
mh_struct = {(a.info["label"], a.info["source"]): a for a in ase_read(HERE / "results/11_au211/mh1_omat_pbe_au211_distinct.extxyz", index=":")}
mh_relaxed = {a.info["label"]: a for a in ase_read(HERE / "results/01_relax/mh1_omat_pbe/relaxed.extxyz", index=":")}
e_cl_own, e_g_own = emod("mh1_omat_pbe", mh_relaxed["Au211_clean"]), emod("mh1_omat_pbe", mh_relaxed["C2H2_gas"])
mh_tab = {r["label"] + "|" + r["source"]: float(r["E_ads_MH1_omat_pbe_eV"]) for r in csv.DictReader(open(HERE / "results/11_au211/mh1_omat_pbe_au211_structures.csv"))}
for n in NAMES:
    a = mh_struct[SRC[n]]
    e_own = emod("mh1_omat_pbe", a) - e_cl_own - e_g_own
    fo = fmod("mh1_omat_pbe", a)
    z = a.positions[:36, 2]
    free = np.ones(len(a), bool)
    free[np.argsort(z)[:18]] = False
    fmx = float(np.abs(fo[free]).max())
    sp_in = parse_in(CR / FR[n][1] / "pw.in")
    dd = sp_in["pos"] - a.positions                                          # the staging script re-centred the slab: a rigid shift is allowed, nothing else
    d = float(np.abs(dd - dd.mean(axis=0)).max())
    shift_z = float(dd.mean(axis=0)[2])
    tab[n]["E_ads_MH1_own"] = e_own
    check(abs(e_own - mh_tab["|".join(SRC[n])]) < 2e-4, f"{n}: MH-1 omat_pbe own-minimum E_ads {e_own:+.4f} (fresh evaluation) equals the table {mh_tab['|'.join(SRC[n])]:+.4f} eV")
    check(fmx <= 0.025, f"{n}: the stored MH-1 structure is a minimum of MH-1 (largest free-atom force {fmx * 1000:.1f} meV/A)")
    check(d < 1e-3 and np.abs(dd.mean(axis=0)[:2]).max() < 1e-6 and sp_in["sym"] == a.get_chemical_symbols(),
          f"{n}: the PBE single point and relaxation started from the stored MH-1 structure up to a rigid z shift of {shift_z:+.3f} A (largest remaining coordinate difference {d:.1e} A)")

# four models at the PBE-relaxed geometries (energies of slab + C2H2, clean slab r26b22 geometry, gas Batch A geometry)
print("-- the four models at the PBE-relaxed geometries")
EM = {}
for m in MODELS:
    ecm, egm = emod(m, clean_at), emod(m, gas_at)
    EM[m] = {n: emod(m, atoms(*tab[n]["geometry"])) - ecm - egm for n in NAMES}
modelcsv = {(r["model"], r["calc"]): r for r in list(csv.DictReader(open(HERE / "results/13_batchJ/models_at_PBE_relaxed_geometries.csv"))) + list(csv.DictReader(open(HERE / "results/15_batchK/models_at_PBE_relaxed_geometries.csv")))}
nbad = 0
for m in MODELS:
    for n in NAMES:
        tv = float(modelcsv[(m, n)]["E_ads_model_eV"])
        nbad += abs(EM[m][n] - tv) >= 2e-4
        tab[n].setdefault("model_E_ads", {})[m] = EM[m][n]
check(nbad == 0, f"all 32 model E_ads at the PBE-relaxed geometries (4 models x 8 structures) equal the tables to 0.2 meV ({nbad} differ)")
# invariance: reverse the atom order and shift the whole system; E_ads must not change
for m in MODELS:
    sym, pos, cell = tab["s211_2"]["geometry"]
    e0 = emod(m, atoms(sym, pos, cell))
    e1 = emod(m, atoms(sym[::-1], (pos + np.array([0.37, -0.52, 0.11]))[::-1], cell))
    check(abs(e0 - e1) < 1e-6, f"{m}: slab + C2H2 energy invariant under atom reordering and a rigid shift ({(e1 - e0) * 1000:+.5f} meV)")

# errors and derived metrics
print("-- errors and derived metrics")
pbe = np.array([tab[n]["E_ads_PBE_relaxed"] for n in NAMES])
pairs = list(itertools.combinations(range(8), 2))
dpbe = np.array([pbe[i] - pbe[j] for i, j in pairs])
rms_dpbe = float(np.sqrt((dpbe ** 2).mean()))
R["pbe_E_ads_relaxed"] = dict(zip(NAMES, [round(float(x), 4) for x in pbe]))
R["pbe_spread"] = dict(range=float(pbe.max() - pbe.min()), std=float(pbe.std()), rms_pair_difference=rms_dpbe)
bonded = np.array([tab[n]["type_after"] == "bonded" for n in NAMES])
R["n_bonded_after_PBE_relaxation"] = int(bonded.sum())
met = {}
cols = {m: np.array([EM[m][n] for n in NAMES]) for m in MODELS}
cols["mh1_omat_pbe_own_minimum"] = np.array([tab[n]["E_ads_MH1_own"] for n in NAMES])
for m, v in cols.items():
    err = v - pbe
    dm = np.array([v[i] - v[j] for i, j in pairs])
    pe = dm - dpbe
    d = dict(mean_error=float(err.mean()), min_error=float(err.min()), max_error=float(err.max()), std_error=float(err.std()), range_error=float(err.max() - err.min()),
             rms_pair_error=float(np.sqrt((pe ** 2).mean())), ratio_pair_error_to_pair_difference=float(np.sqrt((pe ** 2).mean()) / rms_dpbe),
             error_bonded=[float(err[bonded].min()), float(err[bonded].max())], error_nonbonded=[float(err[~bonded].min()), float(err[~bonded].max())],
             words={w: int(sum(word(e) == w for e in err)) for w in ("agrees", "intermediate", "overbinds", "underbinds")}, per_structure=dict(zip(NAMES, [round(float(e), 4) for e in err])))
    for thr in (0.02, 0.05, 0.10):
        tested = [(k, (i, j)) for k, (i, j) in enumerate(pairs) if abs(dpbe[k]) > thr]
        wrong = [(NAMES[i], NAMES[j]) for k, (i, j) in tested if np.sign(dm[k]) != np.sign(dpbe[k])]
        d[f"pairs_thr{int(thr * 100):02d}"] = dict(tested=len(tested), wrong=len(wrong), wrong_pairs=[f"{a}-{b}" for a, b in wrong])
    met[m] = d
R["models_au211"] = met
R["au211_table"] = {n: {k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k, v in tab[n].items() if k != "geometry"} for n in NAMES}
s8 = json.load(open(HERE / "results/17_au211_eight/au211_eight_summary.json"))
for m in ("mp0_medium", "mpa0_medium", "mh1_omat_pbe", "mh1_oc20"):
    check(abs(met[m]["mean_error"] - s8["C4"][m]["mean_error_eV"]) < 2e-4 and abs(met[m]["min_error"] - s8["C4"][m]["min_error_eV"]) < 2e-4 and abs(met[m]["max_error"] - s8["C4"][m]["max_error_eV"]) < 2e-4,
          f"{m}: mean {met[m]['mean_error']:+.3f}, range {met[m]['min_error']:+.3f} to {met[m]['max_error']:+.3f} eV equal the combined table")
    check(met[m]["pairs_thr05"]["wrong"] == s8["C3_ordering"][m]["pairs_ordered_wrongly"] and met[m]["pairs_thr05"]["tested"] == s8["C3_ordering"]["pairs_tested"] == 23,
          f"{m}: {met[m]['pairs_thr05']['wrong']} of {met[m]['pairs_thr05']['tested']} pairs ordered wrongly (margin 0.05 eV) equals the combined table")
    check(met[m]["words"] == {k: v for k, v in s8["C4"][m]["words"].items()}, f"{m}: reading words {met[m]['words']} equal the combined table")
check(met["mh1_omat_pbe_own_minimum"]["pairs_thr05"]["wrong"] == s8["C3_ordering"]["mh1_omat_pbe_own_minimum"] == 0, "MH-1 omat_pbe own-minimum column: 0 of 23 pairs wrong, equals the combined table")
own = {n: tab[n]["E_ads_MH1_own"] - tab[n]["E_ads_PBE_relaxed"] for n in NAMES}
check(all(abs(own[n] - s8["C1_errors"][n]) < 2e-4 for n in NAMES), f"MH-1 own minimum minus PBE: {min(own.values()):+.3f} to {max(own.values()):+.3f} eV, all eight equal the combined table")
R["mh1_own_minus_pbe"] = {n: round(float(own[n]), 4) for n in NAMES}
R["mh1_own_minus_pbe_summary"] = dict(min=min(own.values()), max=max(own.values()), words_all_agree=all(abs(e) <= READ_AGREE for e in own.values()))
# sanity limit: a pure constant offset must give zero pair error (tests the pair metric itself)
off = pbe + 0.7
check(np.allclose([off[i] - off[j] for i, j in pairs], dpbe), "limit case: a constant offset leaves every pair difference unchanged (pair metric is offset-free)")
check(8 == len(NAMES) and len(pairs) == 28 and sum(abs(x) > 0.05 for x in dpbe) == 23, f"28 pairs of the eight structures, 23 with a PBE difference above 0.05 eV")
R["gain_summary"] = dict(min=float(min(tab[n]["gain"] for n in NAMES)), max=float(max(tab[n]["gain"] for n in NAMES)), mean=float(np.mean([tab[n]["gain"] for n in NAMES])))

# stress test of the ranking ratio (added 7 Dec after the first report draft): is the headline carried by one structure, or by the
# bonded-against-physisorbed contrast? Pair error = error_i - error_j and pair difference = PBE_i - PBE_j, so the ratio of one subset needs no model call.
print("-- stress test of the ranking ratio: leave one structure out, bonded six alone")


def ratio_subset(v, idx):
    pr = list(itertools.combinations(idx, 2))
    num = np.array([(v[i] - pbe[i]) - (v[j] - pbe[j]) for i, j in pr])
    den = np.array([pbe[i] - pbe[j] for i, j in pr])
    return float(np.sqrt((num ** 2).mean() / (den ** 2).mean()))


bidx = [i for i in range(8) if bonded[i]]
b5 = [i for i in bidx if NAMES[i] != "s211_6"]
stress = {}
for m in MODELS:
    loo = {NAMES[k]: ratio_subset(cols[m], [i for i in range(8) if i != k]) for k in range(8)}
    stress[m] = dict(all_eight=ratio_subset(cols[m], list(range(8))), leave_one_out=loo, leave_one_out_min=min(loo.values()), leave_one_out_max=max(loo.values()),
                     bonded_six=ratio_subset(cols[m], bidx), bonded_five_without_s211_6=ratio_subset(cols[m], b5))
    check(abs(stress[m]["all_eight"] - met[m]["ratio_pair_error_to_pair_difference"]) < 1e-9,
          f"{m}: ratio from error differences equals the ratio from model pair differences minus PBE pair differences ({stress[m]['all_eight']:.4f})")
    print(f"INFO  {m}: ratio all eight {stress[m]['all_eight']:.2f}; leave one out {stress[m]['leave_one_out_min']:.2f} to {stress[m]['leave_one_out_max']:.2f}; "
          f"six bonded {stress[m]['bonded_six']:.2f}; five bonded without s211_6 {stress[m]['bonded_five_without_s211_6']:.2f}")
check(len(bidx) == 6, "six bonded structures after PBE relaxation")
check(all(stress[m]["leave_one_out_min"] > 1 for m in ("mp0_medium", "mpa0_medium")), "MP-0 and MPA-0: ratio above 1 whichever single structure is left out")
check(all(stress[m]["leave_one_out_max"] < 1 for m in ("mh1_omat_pbe", "mh1_oc20")), "both MH-1 heads: ratio below 1 whichever single structure is left out")
check(stress["mp0_medium"]["bonded_six"] > 1 and stress["mp0_medium"]["bonded_five_without_s211_6"] > 1, "MP-0: ratio above 1 on the six bonded structures alone and without s211_6")
check(stress["mpa0_medium"]["bonded_six"] < 1, f"MPA-0: ratio on the six bonded structures alone is {stress['mpa0_medium']['bonded_six']:.2f}, below 1 (its failure to rank rests on the bonded-against-physisorbed contrast; "
                                              f"without s211_6 it is {stress['mpa0_medium']['bonded_five_without_s211_6']:.2f})")
R["ratio_stress"] = stress

# sensitivity: model-own relaxed references instead of the PBE-geometry references
print("-- sensitivity to the reference slab and gas geometry")
own_dir = {"mp0_medium": "mp0_medium", "mpa0_medium": "mpa0_medium", "mh1_omat_pbe": "mh1_omat_pbe", "mh1_oc20": "mh1_oc20"}
sens = {}
for m in MODELS:
    rel = {a.info["label"]: a for a in ase_read(HERE / "results/01_relax" / own_dir[m] / "relaxed.extxyz", index=":")}
    ec_o, eg_o = emod(m, rel["Au211_clean"]), emod(m, rel["C2H2_gas"])
    ecm, egm = emod(m, clean_at), emod(m, gas_at)
    dlt = {n: (emod(m, atoms(*tab[n]["geometry"])) - ec_o - eg_o) - EM[m][n] for n in NAMES}
    words_same = all(word((EM[m][n] + dlt[n]) - tab[n]["E_ads_PBE_relaxed"]) == word(EM[m][n] - tab[n]["E_ads_PBE_relaxed"]) for n in NAMES)
    # with model-own references the E_ads shifts by one common amount (the references are the same for all eight)
    spread = max(dlt.values()) - min(dlt.values())
    sens[m] = dict(common_shift_eV=float(np.mean(list(dlt.values()))), shift_spread_eV=float(spread), words_unchanged=bool(words_same))
    print(f"INFO  {m}: model-own relaxed clean slab and gas instead of the PBE-geometry ones shift all eight E_ads by {np.mean(list(dlt.values())):+.4f} eV (one common amount, spread {spread:.1e}); offset-free quantities (pair errors, pair counts) cannot change; reading words unchanged: {words_same}")
check(sens["mh1_omat_pbe"]["words_unchanged"] and all(abs(EM["mh1_omat_pbe"][n] + (sens["mh1_omat_pbe"]["common_shift_eV"]) - tab[n]["E_ads_PBE_relaxed"]) <= READ_AGREE for n in NAMES),
      "MH-1 omat_pbe: all eight errors stay within 0.10 eV when the model's own relaxed references replace the PBE-geometry ones")
R["sensitivity_own_references"] = sens

# ============================================================================= 2. Au(111)
print("== 2. Au(111)")
clean111, clean111_in = parse_out(A / "relax_top/relax_clean/pw.out"), parse_in(A / "relax_top/relax_clean/pw.in")
check(clean111["done"] and clean111["bfgs"], "clean Au(111) (Batch A): JOB DONE, bfgs converged")
ec111 = clean111["en"][-1]
c111_at = atoms(clean111["sym"], clean111["pos"], clean111_in["cell"])
phys = {}
for s in ("top", "bridge", "hcp"):
    o, i = parse_out(A / f"relax_{s}/relax_{s}/pw.out"), parse_in(A / f"relax_{s}/relax_{s}/pw.in")
    check(o["done"] and o["bfgs"], f"Au(111) physisorbed {s}: JOB DONE, bfgs converged, {len(o['en'])} energies")
    phys[s] = dict(E=eads(o["en"][-1], ec111, eg), CAu=closest_c_au(o["sym"], o["pos"], i["cell"]), CC=float(np.linalg.norm(o["pos"][-4] - o["pos"][-3])), geom=(o["sym"], o["pos"], i["cell"]))
bonded111 = {}
for s, d in (("bridge", "b5/mp0_bridge"), ("hcp", "b6/mp0_hcp")):
    o, i = parse_out(CR / "r26y_fetch3" / d / "pw.out"), parse_in(CR / "r26y_fetch3" / d / "pw.in")
    check(o["done"] and o["bfgs"], f"Au(111) bonded {s}: JOB DONE, bfgs converged, {len(o['en'])} energies")
    fm = float(np.abs(o["force"][i["flags"][:, 2] == 1]).max() * RY / BOHR * 1000)
    check(fm <= F_LIMIT, f"Au(111) bonded {s}: largest free-atom force {fm:.2f} meV/A")
    bonded111[s] = dict(E=eads(o["en"][-1], ec111, eg), CAu=closest_c_au(o["sym"], o["pos"], i["cell"]), CC=float(np.linalg.norm(o["pos"][-4] - o["pos"][-3])), geom=(o["sym"], o["pos"], i["cell"]))
pa = {r["site"]: r for r in csv.DictReader(open(HERE / "results/05_batchA/relaxed_pbe_vs_models.csv"))}
bc = {r["calc"]: r for r in csv.DictReader(open(HERE / "results/07_batchC/pbe_relaxed_from_model_geometries.csv"))}
for s in phys:
    check(abs(phys[s]["E"] - float(pa[s]["E_ads_PBE_relaxed_eV"])) < 2e-4 and abs(phys[s]["CAu"] - float(pa[s]["min_C_Au_A"])) < 2e-3, f"Au(111) physisorbed {s}: E_ads {phys[s]['E']:+.4f} eV, C-Au {phys[s]['CAu']:.3f} A equal the table")
check(abs(bonded111["bridge"]["E"] - float(bc["mp0_bridge"]["E_ads_PBE_final_eV"])) < 2e-4 and abs(bonded111["hcp"]["E"] - float(bc["mp0_hcp"]["E_ads_PBE_final_eV"])) < 2e-4,
      f"Au(111) bonded bridge {bonded111['bridge']['E']:+.4f} and hcp {bonded111['hcp']['E']:+.4f} eV equal the Batch C table")
check(all(bonded111[s]["CAu"] < 2.2 and 1.30 < bonded111[s]["CC"] < 1.36 for s in bonded111), f"Au(111) bonded: C-Au {bonded111['bridge']['CAu']:.3f} and {bonded111['hcp']['CAu']:.3f} A, C-C {bonded111['bridge']['CC']:.3f} and {bonded111['hcp']['CC']:.3f} A")
# the models at the PBE bonded geometries and at the PBE physisorbed geometries (references at their PBE geometries)
asg = {r["model"] + "|" + r["structure"]: float(r["E_ads_model_at_PBE_geom_eV"]) for r in csv.DictReader(open(HERE / "results/09_models_at_bonded/A_single_points.csv"))}
au111_models = {}
for m in MODELS:
    ecm, egm = emod(m, c111_at), emod(m, gas_at)
    b_br = emod(m, atoms(*bonded111["bridge"]["geom"])) - ecm - egm
    b_hc = emod(m, atoms(*bonded111["hcp"]["geom"])) - ecm - egm
    p_br = emod(m, atoms(*phys["bridge"]["geom"])) - ecm - egm
    au111_models[m] = dict(bonded_bridge=b_br, bonded_hcp=b_hc, phys_bridge=p_br)
    check(abs(b_br - asg[f"{m}|bridge_b5"]) < 2e-4 and abs(b_hc - asg[f"{m}|hcp_b6"]) < 2e-4, f"{m}: E_ads at the PBE bonded geometries {b_br:+.3f} (bridge) and {b_hc:+.3f} eV (hcp) equal Batch 8 table")
R["au111"] = dict(phys={s: dict(E=round(phys[s]["E"], 4), CAu=round(phys[s]["CAu"], 3), CC=round(phys[s]["CC"], 3)) for s in phys},
                  bonded={s: dict(E=round(bonded111[s]["E"], 4), CAu=round(bonded111[s]["CAu"], 3), CC=round(bonded111[s]["CC"], 3)) for s in bonded111},
                  models_at_PBE_geometries={m: {k: round(v, 4) for k, v in au111_models[m].items()} for m in MODELS},
                  models_error_bonded_bridge={m: round(au111_models[m]["bonded_bridge"] - bonded111["bridge"]["E"], 4) for m in MODELS},
                  models_error_bonded_hcp={m: round(au111_models[m]["bonded_hcp"] - bonded111["hcp"]["E"], 4) for m in MODELS})

# path from physisorbed bridge (image 0) to bonded bridge (image 8): PBE single points of Batch F at images 1 to 7
print("-- Au(111) path")
img = {0: dict(E=phys["bridge"]["E"], geom=phys["bridge"]["geom"], CAu=phys["bridge"]["CAu"]), 8: dict(E=bonded111["bridge"]["E"], geom=bonded111["bridge"]["geom"], CAu=bonded111["bridge"]["CAu"])}
for k, (job, d) in enumerate([("b19", "f1"), ("b19", "f2"), ("b19", "f3"), ("b19", "f4"), ("b20", "f5"), ("b20", "f6"), ("b20", "f7")], start=1):
    o, i = parse_out(CR / "r26y_fetch7" / job / d / "pw.out"), parse_in(CR / "r26y_fetch7" / job / d / "pw.in")
    check(o["done"] and len(o["en"]) == 1, f"path image {k}: JOB DONE, one converged SCF")
    img[k] = dict(E=eads(o["en"][-1] - o["d3"][-1], ec111, eg), geom=(i["sym"], i["pos"], i["cell"]), CAu=closest_c_au(i["sym"], i["pos"], i["cell"]))
prof = [r for r in csv.DictReader(open(HERE / "results/14_batchF/neb_path_profile.csv"))]
mcol = {"mh1_omat_pbe": "E_ads_mh1_omat_pbe_eV", "mp0_medium": "E_ads_mp0_medium_eV", "mpa0_medium": "E_ads_mpa0_medium_eV", "mh1_oc20": "E_ads_mh1_oc20_eV"}
path = {m: [] for m in MODELS}
for m in MODELS:
    ecm, egm = emod(m, c111_at), emod(m, gas_at)
    for k in range(9):
        path[m].append(emod(m, atoms(*img[k]["geom"])) - ecm - egm)
nb = 0
for k in range(9):
    r = prof[k]
    nb += abs(img[k]["E"] - float(r["E_ads_PBE_eV"])) >= 2e-4 or abs(img[k]["CAu"] - float(r["closest_C_Au_A"])) >= 2e-3
    for m in MODELS:
        nb += abs(path[m][k] - float(r[mcol[m]])) >= 2e-4
check(nb == 0, f"path profile: PBE energy and C-Au of the 9 images and 36 model energies equal the Batch F table ({nb} differ)")
pbe_path = [img[k]["E"] for k in range(9)]
barrier = {"PBE": max(e - pbe_path[0] for e in pbe_path)}
for m in MODELS:
    barrier[m] = max(e - path[m][0] for e in path[m])
prof_err = {m: float(max(abs((path[m][k] - path[m][0]) - (pbe_path[k] - pbe_path[0])) for k in range(9))) for m in MODELS}   # pre-set definition: relative to image 0
bj = json.load(open(HERE / "results/14_batchF/batchF_summary.json"))
check(abs(barrier["PBE"] - bj["PBE_barrier_eV"]) < 2e-4 and all(abs(barrier[m] - bj["models"][m]["barrier_eV"]) < 2e-4 for m in MODELS) and all(abs(prof_err[m] - bj["models"][m]["max_abs_profile_error_eV"]) < 2e-4 for m in MODELS),
      f"barrier along the path: PBE {barrier['PBE']:.3f}, MH-1 omat_pbe {barrier['mh1_omat_pbe']:.3f}, MP-0 {barrier['mp0_medium']:.3f}, MPA-0 {barrier['mpa0_medium']:.3f}, MH-1 oc20 {barrier['mh1_oc20']:.3f} eV and the largest profile errors equal the Batch F summary")
check(int(np.argmax(pbe_path)) == 6, "PBE maximum along the path is at image 6")
R["path"] = dict(C_Au=[round(img[k]["CAu"], 3) for k in range(9)], PBE=[round(e, 4) for e in pbe_path], models={m: [round(e, 4) for e in path[m]] for m in MODELS},
                 barrier={k: round(v, 4) for k, v in barrier.items()}, max_profile_error={m: round(v, 4) for m, v in prof_err.items()})

# PBE+D3 with everything relaxed under D3 (Batch E): totals include QE's D3 term
print("-- Au(111) PBE+D3 relaxed (Batch E)")
F5 = CR / "r26y_fetch5"
dg, dc = parse_out(F5 / "b11/d3_gas/pw.out"), parse_out(F5 / "b11/d3_clean/pw.out")
d3rel = {}
for k, d in (("bonded_bridge", "b12/d3_bonded_bridge"), ("bonded_hcp", "b13/d3_bonded_hcp"), ("phys_top", "b14/d3_phys_top")):
    o, i = parse_out(F5 / d / "pw.out"), parse_in(F5 / d / "pw.in")
    check(o["done"] and o["bfgs"], f"PBE+D3 {k}: JOB DONE, bfgs converged, {len(o['en'])} energies")
    d3rel[k] = dict(E=eads(o["en"][-1], dc["en"][-1], dg["en"][-1]), CAu=closest_c_au(o["sym"], o["pos"], i["cell"]))
e3 = {r["calc"]: r for r in csv.DictReader(open(HERE / "results/10_batchE/pbe_d3_relaxed.csv"))}
check(all(abs(d3rel[k]["E"] - float(e3["d3_" + k]["E_ads_PBE_D3_relaxed_eV"])) < 2e-4 and abs(d3rel[k]["CAu"] - float(e3["d3_" + k]["closest_C_Au_A"])) < 2e-3 for k in d3rel),
      f"PBE+D3 relaxed E_ads: bonded bridge {d3rel['bonded_bridge']['E']:+.3f}, bonded hcp {d3rel['bonded_hcp']['E']:+.3f}, physisorbed top {d3rel['phys_top']['E']:+.3f} eV (C-Au {d3rel['phys_top']['CAu']:.3f} A) equal the Batch E table")
R["au111_D3_relaxed"] = {k: dict(E=round(v["E"], 4), CAu=round(v["CAu"], 3)) for k, v in d3rel.items()}

# ============================================================================= 3. k-point test
print("== 3. k-point test")
K = CR / "r26y_fetch11"
kd = {("c211_clean", "k7x6"): "b31/c211_clean_k7x6", ("c211_clean", "k10x8"): "b31/c211_clean_k10x8", ("c211_clean", "k13x11"): "b32/c211_clean_k13x11",
      ("s211_2", "k7x6"): "b33/s211_2_k7x6", ("s211_2", "k10x8"): "b33/s211_2_k10x8", ("s211_2", "k13x11"): "b34/s211_2_k13x11",
      ("s211_6", "k7x6"): "b35/s211_6_k7x6", ("s211_6", "k10x8"): "b35/s211_6_k10x8", ("s211_6", "k13x11"): "b36/s211_6_k13x11"}
want = {"k7x6": (7, 6, 1), "k10x8": (10, 8, 1), "k13x11": (13, 11, 1)}
ke = {}
for (s, mesh), d in kd.items():
    o, i = parse_out(K / d / "pw.out"), parse_in(K / d / "pw.in")
    check(o["done"] and len(o["en"]) == 1 and i["k"] == want[mesh], f"k test {s} {mesh}: JOB DONE, one SCF, pw.in mesh {i['k']}")
    ke[(s, mesh)] = o["en"][-1]
for s, src in (("c211_clean", CR / "r26y_fetch8/b22/c211_clean_c/pw.out"), ("s211_2", CR / "r26y_fetch9/b24/s211_2_r/pw.out"), ("s211_6", CR / "r26y_fetch9/b26/s211_6_r/pw.out")):
    last = parse_out(src)["en"][-1]
    check(abs(ke[(s, "k7x6")] - last) * RY * 1000 < 0.01, f"k test control {s}: 7x6x1 SCF reproduces the relaxation's last energy to {(ke[(s, 'k7x6')] - last) * RY * 1000:+.4f} meV")
kt = {}
for s in ("s211_2", "s211_6"):
    e = {mesh: eads(ke[(s, mesh)], ke[("c211_clean", mesh)], eg) for mesh in want}
    kt[s] = dict(E_ads=e, d10_7=e["k10x8"] - e["k7x6"], d13_7=e["k13x11"] - e["k7x6"], d13_10=e["k13x11"] - e["k10x8"])
kcsv = {r["structure"]: r for r in csv.DictReader(open(HERE / "results/16_ktest/ktest_eads.csv"))}
check(all(abs(kt[s]["E_ads"]["k7x6"] - float(kcsv[s]["E_ads_k7x6_eV"])) < 2e-4 and abs(kt[s]["E_ads"]["k13x11"] - float(kcsv[s]["E_ads_k13x11_eV"])) < 2e-4 for s in kt),
      f"k test E_ads (7x6, 10x8, 13x11): s211_2 {kt['s211_2']['E_ads']['k7x6']:+.4f}, {kt['s211_2']['E_ads']['k10x8']:+.4f}, {kt['s211_2']['E_ads']['k13x11']:+.4f}; s211_6 {kt['s211_6']['E_ads']['k7x6']:+.4f}, {kt['s211_6']['E_ads']['k10x8']:+.4f}, {kt['s211_6']['E_ads']['k13x11']:+.4f} eV equal the table")
adequate = all(abs(kt[s]["d13_7"]) <= 0.010 and abs(kt[s]["d13_10"]) <= 0.005 for s in kt)
check(not adequate and max(abs(kt[s]["d13_10"]) for s in kt) > 0.005, f"pre-set rule (|13x11 - 7x6| <= 10 meV and |13x11 - 10x8| <= 5 meV for both): NOT met, reading 'not converged within 13x11' recomputed (largest 13x11 - 10x8 {max(abs(kt[s]['d13_10']) for s in kt) * 1000:.1f} meV)")
mh_own_err_k = {s: tab[s]["E_ads_MH1_own"] - kt[s]["E_ads"]["k13x11"] for s in kt}
check(all(abs(e) <= READ_AGREE for e in mh_own_err_k.values()), f"MH-1 own-minimum errors against the 13x11 values {mh_own_err_k['s211_2']:+.3f} and {mh_own_err_k['s211_6']:+.3f} eV: reading 'agrees' unchanged")
R["ktest"] = {s: dict(E_ads={k: round(v, 4) for k, v in kt[s]["E_ads"].items()}, d10_7=round(kt[s]["d10_7"], 4), d13_7=round(kt[s]["d13_7"], 4), d13_10=round(kt[s]["d13_10"], 4)) for s in kt}
R["ktest"]["rule_met"] = bool(adequate)
R["ktest"]["mh1_own_error_at_13x11"] = {s: round(float(v), 4) for s, v in mh_own_err_k.items()}

# ============================================================================= write
R["counts"] = dict(raw_qe_files_parsed=len(files_parsed), checks_passed=passed, checks_failed=failed)
json.dump(R, open(OUT / "report_numbers.json", "w"), indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else (float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))
with open(OUT / "au211_eight_recomputed.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["calc", "E_ads_PBE_relaxed", "E_ads_PBE_single_point", "gain", "CAu_before", "CAu_after", "type_after", "E_ads_MH1_own"] + [f"E_ads_{m}" for m in MODELS])
    for n in NAMES:
        t = tab[n]
        w.writerow([n] + [round(t[k], 4) if isinstance(t[k], float) else t[k] for k in ("E_ads_PBE_relaxed", "E_ads_PBE_single_point", "gain", "CAu_before", "CAu_after", "type_after", "E_ads_MH1_own")] + [round(EM[m][n], 4) for m in MODELS])
with open(OUT / "path_profile_recomputed.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["image", "closest_C_Au_A", "PBE"] + MODELS)
    for k in range(9):
        w.writerow([k, round(img[k]["CAu"], 3), round(pbe_path[k], 4)] + [round(path[m][k], 4) for m in MODELS])
print(f"\n{len(files_parsed)} raw QE files parsed with regular expressions")
print(f"{passed} checks passed, {failed} failed")
raise SystemExit(1 if failed else 0)
