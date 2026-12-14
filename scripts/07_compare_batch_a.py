# %% 07  Batch A (PBE, Au(111) + C2H2) against the four MACE models
# Reads the fetched Quantum ESPRESSO outputs in qe_outputs/batchA_fetch*/ (newest complete copy of each
# pw.out wins) and compares, with the metrics fixed in README.md, pre-set metrics:
#   A. rigid height scan: PBE E_int(h) against each model's E_int(h) (results/03_height_scan), at the same
#      unrelaxed geometries; forces of every model against PBE on the same 18 geometries
#   B. relaxations: PBE E_ads at top, bridge, hcp (k 6x6x1, no dispersion) against (i) each model at its own
#      minimum (results/02_tables), (ii) each model evaluated at the PBE geometries; metric 3 (site to site
#      differences) and metric 4 (pairs ordered wrongly, PBE difference above 0.05 eV)
#   C. committee test (as in Example_MLIP, M0): does the spread of the four models track their error?
# Parts that need outputs not yet finished are skipped with a message. Runs as one Jupyter cell or as
# `python scripts/07_compare_batch_a.py`. Nothing here is checked independently yet (see check_batch_a.py).

from pathlib import Path
import json
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from ase.io import read
from scipy import stats

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
CACHE = Path.home() / ".cache" / "mace"
MODELS = {
    "mp0_medium": (CACHE / "20231203mace128L1_epoch199model", None),
    "mh1_omat_pbe": (CACHE / "mace-mh-1.model", "omat_pbe"),
    "mh1_oc20": (CACHE / "mace-mh-1.model", "oc20_usemppbe"),
    "mpa0_medium": (HERE / "weights" / "mace-mpa-0-medium.model", None),
}
COLOURS = {"mp0_medium": "#0072B2", "mpa0_medium": "#009E73", "mh1_omat_pbe": "#D55E00", "mh1_oc20": "#CC79A7"}
FETCH_DIRS = sorted((HERE / "qe_outputs").glob("batchA_fetch*"), reverse=True)     # newest first
OUT = HERE / "results" / "05_batchA"
SCAN_CSV = HERE / "results" / "03_height_scan" / "height_scan.csv"
ADS_CSV = HERE / "results" / "02_tables" / "adsorption_all.csv"
SITES = ["top", "bridge", "hcp"]
HEIGHTS = [2.2, 2.6, 3.0, 3.4, 4.0, 5.0]
RY = 13.605693123            # eV per Ry (CODATA 2018)
ORDER_EV = 0.05              # metric 4 threshold
CONTACT = 2.8                # Angstrom
# --------------------------------------------------------------------------

OUT.mkdir(parents=True, exist_ok=True)


def find_out(rel):
    """Text of the newest fetched copy of a pw.out that is complete, else the newest partial one, else None."""
    partial = None
    for d in FETCH_DIRS:
        f = d / rel / "pw.out"
        if f.exists():
            t = f.read_text(errors="replace")
            if "JOB DONE" in t:
                return f, t, True
            partial = partial or (f, t, False)
    return partial if partial else (None, None, False)


def energies(txt):
    return [float(x) * RY for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+)\s+Ry", txt, re.M)]


def relax_status(txt):
    if "bfgs converged" in txt or "End of BFGS Geometry Optimization" in txt:
        m = re.search(r"bfgs converged in\s+(\d+) scf cycles and\s+(\d+) bfgs steps", txt)
        return "converged", int(m.group(2)) if m else None
    if "maximum number of steps has been reached" in txt.lower():
        return "max steps reached", len(energies(txt)) - 1
    if "Maximum CPU time exceeded" in txt:
        return "stopped by time limit", len(energies(txt)) - 1
    return ("finished without a BFGS message" if "JOB DONE" in txt else "running or incomplete"), len(energies(txt)) - 1


def spread_vs_error(pred_stack, ref):
    """Inter-model force spread against the error of the model mean, per atom (after Example_MLIP casebook.metrics)."""
    pred_stack = np.asarray(pred_stack, float)
    mean_pred = pred_stack.mean(axis=0)
    spread = np.linalg.norm(pred_stack.std(axis=0, ddof=1), axis=1)
    error = np.linalg.norm(mean_pred - ref, axis=1)
    rho, p = stats.spearmanr(spread, error)
    return spread, error, float(rho), float(p)


from mace.calculators import MACECalculator
calcs = {}
for name, (path, head) in MODELS.items():
    kw = {"head": head} if head else {}
    calcs[name] = MACECalculator(model_paths=str(path), device="cpu", default_dtype="float64", **kw)


def model_e_f(atoms, name):
    b = atoms.copy()
    b.calc = calcs[name]
    return b.get_potential_energy(), b.get_forces()


res = dict(fetch_dirs=[d.name for d in FETCH_DIRS])
if not FETCH_DIRS:
    raise SystemExit("no qe_outputs/batchA_fetch* folder yet: fetch the outputs first (read only)")

# ---------------- A. rigid scan ----------------
rows, force_stack = [], []
_, t_clean, ok_c = find_out("scan_top/clean_unrelaxed_k6")
_, t_gas, ok_g = find_out("scan_top/gas_rigid")
scan_df = pd.read_csv(SCAN_CSV)
scan_df["height_A"] = scan_df.height_A.round(1)
scan_force_rows = []
if ok_c and ok_g:
    e_clean, e_gas = energies(t_clean)[-1], energies(t_gas)[-1]
    for site in SITES:
        for h in HEIGHTS:
            rel = f"scan_{site}/{site}_h{h:.1f}"
            f, t, ok = find_out(rel)
            if not ok:
                continue
            e = energies(t)[-1]
            pbe = e - e_clean - e_gas
            row = dict(site=site, height_A=h, E_int_PBE_eV=pbe)
            for m in MODELS:
                s = scan_df[(scan_df.model == m) & (scan_df.label == f"Au111_{site}_para") & (scan_df.height_A == h)]
                row[f"E_int_{m}_eV"] = float(s.E_int_eV.iloc[0]) if len(s) else np.nan
            rows.append(row)
            pw = read(f.parent / "pw.out", format="espresso-out")
            fd = pw.get_forces()
            stack = []
            for m in MODELS:
                _, fm = model_e_f(pw, m)
                stack.append(fm)
                d = fm - fd
                sym = np.array(pw.get_chemical_symbols())
                scan_force_rows.append(dict(site=site, height_A=h, model=m, rmse_all=float(np.sqrt((d ** 2).mean())),
                                            rmse_Au=float(np.sqrt((d[sym == "Au"] ** 2).mean())),
                                            rmse_C=float(np.sqrt((d[sym == "C"] ** 2).mean())),
                                            rmse_H=float(np.sqrt((d[sym == "H"] ** 2).mean()))))
            force_stack.append((np.array(stack), fd))
scan = pd.DataFrame(rows)
if len(scan):
    scan.to_csv(OUT / "scan_pbe_vs_models.csv", index=False, float_format="%.4f")
    pd.DataFrame(scan_force_rows).to_csv(OUT / "scan_forces_vs_pbe.csv", index=False, float_format="%.4f")
    print(f"A. rigid scan: {len(scan)} of {len(SITES) * len(HEIGHTS)} PBE points available")
    print("PBE E_int(h), eV (no relaxation, no D3, k 6x6x1):")
    print(scan.pivot_table(index="height_A", columns="site", values="E_int_PBE_eV")[SITES].round(3).to_string())
    summ = {}
    for m in MODELS:
        err = scan[f"E_int_{m}_eV"] - scan.E_int_PBE_eV
        summ[m] = dict(mean_error_eV=float(err.mean()), rmse_eV=float(np.sqrt((err ** 2).mean())), max_abs_eV=float(err.abs().max()))
        fr = pd.DataFrame(scan_force_rows)
        fr = fr[fr.model == m]
        summ[m]["force_rmse_all_meV_per_A"] = float(np.sqrt((fr.rmse_all ** 2).mean()) * 1000)
        summ[m]["force_rmse_C_meV_per_A"] = float(np.sqrt((fr.rmse_C ** 2).mean()) * 1000)
    res["scan_models_vs_pbe"] = summ
    print("\nmodel against PBE over the scan points (E_int error in eV; force RMSE per component in meV/A):")
    print(pd.DataFrame(summ).T.round(3).to_string())
    for site in SITES:
        s = scan[scan.site == site]
        if len(s):
            k = s.E_int_PBE_eV.idxmin()
            print(f"  PBE scan minimum {site}: {s.loc[k, 'E_int_PBE_eV']:.3f} eV at {s.loc[k, 'height_A']:.1f} A")
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
    for ax, site in zip(axes, SITES):
        s = scan[scan.site == site]
        for m in MODELS:
            ax.plot(s.height_A, s[f"E_int_{m}_eV"], "o-", color=COLOURS[m], label=m, lw=1.4, ms=4)
        ax.plot(s.height_A, s.E_int_PBE_eV, "s-", color="k", label="PBE (QE)", lw=2.2, ms=5)
        ax.axhline(0, color="0.75", lw=0.8)
        ax.set_title(f"Au(111) {site}")
        ax.set_xlabel("height of C2H2 above top Au layer (A)")
        ax.grid(color="0.92")
    axes[0].set_ylabel("rigid E_int (eV), no D3")
    axes[-1].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "scan_pbe_vs_models.png", dpi=200)
else:
    print("A. rigid scan: references or scan outputs not complete yet; skipped")

# ---------------- B. relaxations ----------------
geoms, e_pbe, status = {}, {}, {}
for name, rel in (("clean", "relax_top/relax_clean"), ("gas", "relax_bridge/relax_gas"),
                  ("top", "relax_top/relax_top"), ("bridge", "relax_bridge/relax_bridge"), ("hcp", "relax_hcp/relax_hcp")):
    f, t, ok = find_out(rel)
    if f is None:
        status[name] = ("not started or not fetched", None)
        continue
    status[name] = relax_status(t)
    es = energies(t)
    if es:
        try:
            geoms[name] = read(f, format="espresso-out", index=-1)
            e_pbe[name] = es[-1]
        except Exception as err:                     # a partial copy of a running job may not parse
            status[name] = (f"unreadable partial output ({type(err).__name__})", status[name][1])
res["relax_status"] = {k: dict(status=v[0], bfgs_steps=v[1]) for k, v in status.items()}
print("\nB. relaxation status:", {k: f"{v[0]} ({v[1]} steps)" for k, v in status.items()})
if "clean" in geoms and "gas" in geoms:
    ads_rows = []
    own = pd.read_csv(ADS_CSV)
    for site in SITES:
        if site not in geoms or status[site][0] not in ("converged", "max steps reached", "stopped by time limit"):
            continue
        g = geoms[site]
        c = [a.index for a in g if a.symbol == "C"]
        au = [a.index for a in g if a.symbol == "Au"]
        d = g.get_distances(c[0], au, mic=True), g.get_distances(c[1], au, mic=True)
        n_contact = int(((np.minimum(d[0], d[1])) < CONTACT).sum())
        row = dict(site=site, status=status[site][0], bfgs_steps=status[site][1],
                   E_ads_PBE_relaxed_eV=e_pbe[site] - e_pbe["clean"] - e_pbe["gas"],
                   n_au_contact=n_contact, min_C_Au_A=float(min(d[0].min(), d[1].min())),
                   CC_A=float(g.get_distance(c[0], c[1], mic=True)))
        pbe_f = g.get_forces()
        for m in MODELS:
            sel = own[(own.model == m) & (own.label == f"Au111_{site}_para")]
            row[f"E_ads_{m}_own_min_eV"] = float(sel.E_ads_eV.iloc[0]) if len(sel) else np.nan
            e_a, f_a = model_e_f(g, m)
            e_c, _ = model_e_f(geoms["clean"], m)
            e_g, _ = model_e_f(geoms["gas"], m)
            row[f"E_ads_{m}_at_PBE_geom_eV"] = e_a - e_c - e_g
            row[f"force_rmse_{m}_at_PBE_geom_meV_per_A"] = float(np.sqrt(((f_a - pbe_f) ** 2).mean()) * 1000)
        ads_rows.append(row)
    ads = pd.DataFrame(ads_rows)
    if len(ads):
        ads.to_csv(OUT / "relaxed_pbe_vs_models.csv", index=False, float_format="%.4f")
        print("\nPBE relaxed E_ads (eV, k 6x6x1, no dispersion) and the models:")
        show = ["site", "status", "bfgs_steps", "E_ads_PBE_relaxed_eV", "n_au_contact", "min_C_Au_A", "CC_A"]
        print(ads[show].round(3).to_string(index=False))
        print("\nmodel E_ads at its OWN minimum (eV) | at the PBE geometry (eV):")
        for m in MODELS:
            print(f"  {m:<14s} own: " + "  ".join(f"{r.site} {getattr(r, f'E_ads_{m}_own_min_eV'):7.3f}" for r in ads.itertuples())
                  + "   | at PBE geom: " + "  ".join(f"{r.site} {getattr(r, f'E_ads_{m}_at_PBE_geom_eV'):7.3f}" for r in ads.itertuples()))
        summ = {}
        pairs = [(a, b) for i, a in enumerate(ads.site) for b in list(ads.site)[i + 1:]]
        for m in MODELS:
            e = {}
            for kind in ("own_min", "at_PBE_geom"):
                v = ads.set_index("site")[f"E_ads_{m}_{kind}_eV"]
                p = ads.set_index("site").E_ads_PBE_relaxed_eV
                err_site = (v - p)
                diff_err = [abs((v[a] - v[b]) - (p[a] - p[b])) for a, b in pairs]
                wrong = [(a, b) for a, b in pairs if abs(p[a] - p[b]) > ORDER_EV and np.sign(v[a] - v[b]) != np.sign(p[a] - p[b])]
                tested = [(a, b) for a, b in pairs if abs(p[a] - p[b]) > ORDER_EV]
                e[kind] = dict(mean_offset_eV=float(err_site.mean()), mae_eV=float(err_site.abs().mean()),
                               site_difference_error_mean_eV=float(np.mean(diff_err)) if diff_err else None,
                               pairs_tested=len(tested), pairs_ordered_wrongly=len(wrong))
            e["force_rmse_at_PBE_geom_meV_per_A_mean"] = float(ads[f"force_rmse_{m}_at_PBE_geom_meV_per_A"].mean())
            summ[m] = e
        res["relaxed_models_vs_pbe"] = summ
        print("\nmetrics 2 to 4 over the sites available (offset and MAE of E_ads; mean error of site-to-site differences; ordering):")
        for m, e in summ.items():
            print(f"  {m:<14s} own min: offset {e['own_min']['mean_offset_eV']:+.3f} MAE {e['own_min']['mae_eV']:.3f} diff-error {e['own_min']['site_difference_error_mean_eV']:.3f} "
                  f"wrong {e['own_min']['pairs_ordered_wrongly']}/{e['own_min']['pairs_tested']}   |  at PBE geom: offset {e['at_PBE_geom']['mean_offset_eV']:+.3f} "
                  f"MAE {e['at_PBE_geom']['mae_eV']:.3f} diff-error {e['at_PBE_geom']['site_difference_error_mean_eV']:.3f} "
                  f"wrong {e['at_PBE_geom']['pairs_ordered_wrongly']}/{e['at_PBE_geom']['pairs_tested']}")
        for site in ads.site:
            g = geoms[site]
            pw_f = g.get_forces()
            stack = np.array([model_e_f(g, m)[1] for m in MODELS])
            force_stack.append((stack, pw_f))
else:
    print("B. relaxed clean slab or gas not complete yet; relaxed E_ads skipped")

# ---------------- C. committee test ----------------
if force_stack:
    spreads, errors = [], []
    for stack, ref in force_stack:
        s, e, _, _ = spread_vs_error(stack, ref)
        spreads.append(s)
        errors.append(e)
    s, e = np.concatenate(spreads), np.concatenate(errors)
    rho, p = stats.spearmanr(s, e)
    res["committee_forces"] = dict(spearman_rho=float(rho), p=float(p), n_atoms=int(len(s)), n_structures=len(force_stack),
                                   median_spread_meV_per_A=float(np.median(s) * 1000), median_error_of_mean_meV_per_A=float(np.median(e) * 1000),
                                   ratio_median_error_over_median_spread=float(np.median(e) / np.median(s)))
    print(f"\nC. committee of four models on {len(force_stack)} PBE structures, {len(s)} atoms: Spearman(spread, error of the mean) = {rho:.2f}; "
          f"median spread {np.median(s) * 1000:.0f} meV/A, median error of the mean {np.median(e) * 1000:.0f} meV/A")
if len(scan) >= 6:
    sp = scan[[f"E_int_{m}_eV" for m in MODELS]].std(axis=1, ddof=1)
    er = (scan[[f"E_int_{m}_eV" for m in MODELS]].mean(axis=1) - scan.E_int_PBE_eV).abs()
    rho, p = stats.spearmanr(sp, er)
    res["committee_scan_energy"] = dict(spearman_rho=float(rho), p=float(p), n_points=int(len(sp)))
    print(f"   scan energies, {len(sp)} points: Spearman(spread across models, |error of the mean|) = {rho:.2f}")

(OUT / "batchA_comparison.json").write_text(json.dumps(res, indent=1, default=float))
print(f"\nwrote {OUT}")
