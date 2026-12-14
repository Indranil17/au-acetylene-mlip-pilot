# %% 30  Au(211) k-point convergence test of E_ads (r26b31 to r26b36): implements, without change, the RULES K1 to K3 written in the header of
# 29_stage_ktest.py on 4 Dec 2026 before any output of b31 to b36 existed.
#  K1 control: the 7x6x1 energy of each structure equals the last energy of the relaxation it came from within 0.5 meV (informational: if it
#     fails the meshes stay comparable because they share one geometry).
#  K2 E_ads(m) = E(slab + C2H2, m) - E(clean, m) - E_gas (Batch A PBE gas); verdict over s211_2 and s211_6 together: "7x6x1 adequate" if
#     |E_ads(13x11) - E_ads(7x6)| <= 0.010 eV and |E_ads(13x11) - E_ads(10x8)| <= 0.005 eV for both; "7x6x1 not adequate, 10x8 and 13x11 agree"
#     if only the second holds for both (the shift E_ads(13x11) - E_ads(7x6) is the k correction of the geometry-fixed E_ads); otherwise
#     "not converged within 13x11".
#  K3 informational: total-energy differences between meshes, the R1 error of RESULTS section 13 recomputed with E_ads(13x11) and whether its
#     reading word changes.
# Reads FETCH_ROOT/{b31..b36}/<calc>/pw.out (default qe_outputs/r26y_fetch11); writes OUT_DIR (default results/16_ktest).
# Runs as `python scripts/30_compare_ktest.py`. Not checked independently until check_ktest.py agrees.

from pathlib import Path
import csv
import json
import os
import re

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
FETCH = Path(os.environ.get("FETCH_ROOT", HERE / "qe_outputs" / "r26y_fetch11"))
OUT = Path(os.environ.get("OUT_DIR", HERE / "results" / "16_ktest"))
MANIFEST = HERE / "results" / "06_batchB" / "manifest_au211_ktest_b31b36.csv"
CR = HERE / "qe_outputs"
RELAX_OUT = {"c211_clean": CR / "r26y_fetch8/b22/c211_clean_c/pw.out", "s211_2": CR / "r26y_fetch9/b24/s211_2_r/pw.out",
             "s211_6": CR / "r26y_fetch9/b26/s211_6_r/pw.out"}
GAS = CR / "batchA_fetch3" / "relax_bridge" / "relax_gas" / "pw.out"
MH1 = HERE / "results" / "11_au211" / "mh1_omat_pbe_au211_structures.csv"
SP_SRC = {"s211_2": ("Au211_terrace_top_para", "MP0_start"), "s211_6": ("Au211_edge_bridge_acrossedge", "MP0_start")}
RY = 13.605693123
TOL_K1_MEV, TOL_13_7, TOL_13_10 = 0.5, 0.010, 0.005
MESHES = ["k7x6", "k10x8", "k13x11"]
ADS = ["s211_2", "s211_6"]
# --------------------------------------------------------------------------


def last_energy(t):
    b = re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", t, re.M)
    return float(b[-1]) * RY if b else None


def rule_a(e):
    return "agrees" if abs(e) <= 0.10 else ("overbinds" if e <= -0.25 else ("underbinds" if e >= 0.25 else "intermediate"))


OUT.mkdir(parents=True, exist_ok=True)
e_gas = last_energy(GAS.read_text(errors="replace"))
mh1_rows = {(r["label"], r["source"]): r for r in csv.DictReader(open(MH1))}
E, rows = {}, []
for r in csv.DictReader(open(MANIFEST)):
    st, mk = r["structure"], r["mesh"]
    f = FETCH / r["job"] / r["calc_dir"] / "pw.out"
    if not f.exists():
        print(f"{st} {mk}: not fetched yet")
        continue
    t = f.read_text(errors="replace")
    ok = "JOB DONE" in t and t.count("convergence has been achieved") == 1 and len(re.findall(r"^!", t, re.M)) == 1 and "Error in routine" not in t
    nk = re.search(r"number of k points=\s*(\d+)", t)
    e = last_energy(t)
    rows.append(dict(structure=st, mesh=mk, kmesh=r["kmesh"], n_kpoints=int(nk.group(1)) if nk else "", finished_and_converged=ok, E_total_eV=round(e, 6) if e else ""))
    print(f"{st:<11s} {mk:<7s} k {r['kmesh']:<6s} {nk.group(1) if nk else '?':>3s} k points, {'finished, one converged SCF' if ok else 'NOT a finished converged SCF'}, E {e:.6f} eV" if e else f"{st} {mk}: no energy")
    if ok:
        E[(st, mk)] = e
summary = {"K1": {}, "K2": {}}
# K1 control
for st, src in RELAX_OUT.items():
    if (st, "k7x6") in E:
        er = last_energy(src.read_text(errors="replace"))
        d = (E[(st, "k7x6")] - er) * 1000
        summary["K1"][st] = dict(control_minus_last_relaxation_meV=round(d, 4), passed=abs(d) <= TOL_K1_MEV)
        print(f"K1 {st}: 7x6x1 control minus the relaxation's last energy {d:+.4f} meV ({'ok' if abs(d) <= TOL_K1_MEV else 'FAIL, cause first'})")
# K2 E_ads per mesh
eads = {}
for st in ADS:
    for mk in MESHES:
        if (st, mk) in E and ("c211_clean", mk) in E:
            eads[(st, mk)] = E[(st, mk)] - E[("c211_clean", mk)] - e_gas
tab = []
for st in ADS:
    line = {m: eads.get((st, m)) for m in MESHES}
    print(f"K2 {st}: E_ads " + "  ".join(f"{m} {line[m]:+.4f}" if line[m] is not None else f"{m} missing" for m in MESHES) + " eV")
    d = {}
    if line["k10x8"] is not None and line["k7x6"] is not None:
        d["10x8_minus_7x6"] = line["k10x8"] - line["k7x6"]
    if line["k13x11"] is not None and line["k7x6"] is not None:
        d["13x11_minus_7x6"] = line["k13x11"] - line["k7x6"]
    if line["k13x11"] is not None and line["k10x8"] is not None:
        d["13x11_minus_10x8"] = line["k13x11"] - line["k10x8"]
    print("   differences (eV): " + ", ".join(f"{k} {v:+.4f}" for k, v in d.items()))
    tab.append(dict(structure=st, **{f"E_ads_{m}_eV": (round(line[m], 4) if line[m] is not None else "") for m in MESHES}, **{f"{k}_eV": round(v, 4) for k, v in d.items()}))
    summary["K2"][st] = {k: round(v, 4) for k, v in d.items()}
complete = all(k in summary["K2"][st] for st in ADS for k in ("13x11_minus_7x6", "13x11_minus_10x8"))
if complete:
    c1 = all(abs(summary["K2"][st]["13x11_minus_7x6"]) <= TOL_13_7 for st in ADS)
    c2 = all(abs(summary["K2"][st]["13x11_minus_10x8"]) <= TOL_13_10 for st in ADS)
    if c1 and c2:
        verdict = "7x6x1 adequate"
    elif c2:
        verdict = "7x6x1 not adequate, 10x8 and 13x11 agree (k correction: " + ", ".join(f"{st} {summary['K2'][st]['13x11_minus_7x6']:+.4f} eV" for st in ADS) + ")"
    else:
        verdict = "not converged within 13x11"
    summary["K2"]["verdict"] = verdict
    print(f"K2 verdict: {verdict}")
else:
    summary["K2"]["verdict"] = "incomplete (not all meshes finished)"
    print("K2 verdict: incomplete (not all meshes finished)")
# K3 informational
print("K3 total-energy differences between meshes (meV):")
summary["K3"] = {"total_energy_differences_meV": {}, "R1": {}}
for st in ["c211_clean"] + ADS:
    if all((st, m) in E for m in MESHES):
        dd = {"10x8_minus_7x6": (E[(st, "k10x8")] - E[(st, "k7x6")]) * 1000, "13x11_minus_10x8": (E[(st, "k13x11")] - E[(st, "k10x8")]) * 1000}
        summary["K3"]["total_energy_differences_meV"][st] = {k: round(v, 3) for k, v in dd.items()}
        print(f"   {st}: " + ", ".join(f"{k} {v:+.3f}" for k, v in dd.items()))
for st in ADS:
    if (st, "k13x11") in eads and (st, "k7x6") in eads:
        mh = float(mh1_rows[SP_SRC[st]]["E_ads_MH1_omat_pbe_eV"])
        e7 = eads[(st, "k7x6")]
        e13 = eads[(st, "k13x11")]
        summary["K3"]["R1"][st] = dict(R1_error_7x6=round(mh - e7, 4), reading_7x6=rule_a(mh - e7), R1_error_13x11=round(mh - e13, 4), reading_13x11=rule_a(mh - e13), word_changes=rule_a(mh - e7) != rule_a(mh - e13))
        print(f"   R1 {st}: MH-1 own {mh:+.4f}; error against E_ads(7x6) {mh - e7:+.4f} ({rule_a(mh - e7)}), against E_ads(13x11) {mh - e13:+.4f} ({rule_a(mh - e13)})")
if rows:
    with open(OUT / "ktest_energies.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
if tab:
    keys = []
    for r in tab:
        keys += [k for k in r if k not in keys]
    with open(OUT / "ktest_eads.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(tab)
json.dump(summary, open(OUT / "ktest_summary.json", "w"), indent=1, default=str)
print("wrote", OUT)
