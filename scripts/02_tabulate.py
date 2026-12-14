# %% 02  Tabulate Tier 1: adsorption energies and the spread between the models
# Reads results/01_relax/energies.csv. E_ads = E(surface + C2H2) - E(clean surface)
# - E(C2H2 gas), each from the same model and each relaxed (slabs with the bottom
# half fixed). No D3 anywhere. There is NO DFT in Tier 1, so nothing here is an
# error: the spread between models says where they disagree, and agreement says
# nothing about accuracy (all share training data). Runs as one Jupyter cell or
# as `python scripts/02_tabulate.py`.

from pathlib import Path
import itertools
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ----------------------------- CONFIG ------------------------------------
HERE = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
RELAX = HERE / "results" / "01_relax"
OUT = HERE / "results" / "02_tables"
ORDER_EV = 0.05          # a pair of sites counts as ordered if the energies differ by more than this
PHYSI_A = 3.0            # closest C-Au above this: acetylene is not bound to a site
COLOURS = {"mp0_medium": "#0072B2", "mpa0_medium": "#009E73",
           "mh1_omat_pbe": "#D55E00", "mh1_oc20": "#CC79A7"}
# --------------------------------------------------------------------------

df = pd.read_csv(RELAX / "energies.csv")
df["converged"] = df["converged"].astype(bool)
models = list(dict.fromkeys(df["model"]))
OUT.mkdir(parents=True, exist_ok=True)

rows = []
for mname, g in df.groupby("model", sort=False):
    e_gas = float(g.loc[g.label == "C2H2_gas", "E_eV"].iloc[0])
    e_clean = {r.surface: float(r.E_eV) for r in g[g.kind == "clean"].itertuples()}
    for r in g[g.kind == "ads"].itertuples():
        rows.append(dict(model=mname, surface=r.surface, site=r.site, orient=r.orient, label=r.label,
                         E_ads_eV=float(r.E_eV) - e_clean[r.surface] - e_gas,
                         converged=r.converged, steps=r.steps, n_au_contact=r.n_au_contact,
                         intended_contacts=r.start_contacts, min_C_Au=r.min_C_Au, CC_dist=r.CC_dist,
                         site_kept=(r.n_au_contact == r.start_contacts),
                         physisorbed=bool(r.min_C_Au > PHYSI_A)))
ads = pd.DataFrame(rows)
ads.to_csv(OUT / "adsorption_all.csv", index=False, float_format="%.4f")

# best orientation per (model, surface, site): converged, site kept if any such row exists
best = []
for (mname, surf, site), g in ads.groupby(["model", "surface", "site"], sort=False):
    pool = g[g.converged & g.site_kept]
    tag = "kept"
    if pool.empty:
        pool, tag = g[g.converged], "site_changed"
    if pool.empty:
        pool, tag = g, "not_converged"
    r = pool.loc[pool.E_ads_eV.idxmin()]
    best.append(dict(model=mname, surface=surf, site=site, orient=r.orient, E_ads_eV=r.E_ads_eV,
                     n_au_contact=r.n_au_contact, intended_contacts=r.intended_contacts,
                     min_C_Au=r.min_C_Au, physisorbed=r.physisorbed, status=tag,
                     n_orient_converged=int(g.converged.sum()), n_orient=len(g)))
best = pd.DataFrame(best)
best.to_csv(OUT / "adsorption_by_site.csv", index=False, float_format="%.4f")

wide = best.pivot_table(index=["surface", "site"], columns="model", values="E_ads_eV", sort=False)[models]
wide["spread_max_minus_min"] = wide[models].max(axis=1) - wide[models].min(axis=1)
wide.to_csv(OUT / "adsorption_wide_eV.csv", float_format="%.4f")

# pairs of sites on one surface: do two models order them the same way?
pair_rows = []
for surf, sub in best.groupby("surface", sort=False):
    sites = list(dict.fromkeys(sub.site))
    for ma, mb in itertools.combinations(models, 2):
        ea = sub[sub.model == ma].set_index("site").E_ads_eV
        eb = sub[sub.model == mb].set_index("site").E_ads_eV
        for s1, s2 in itertools.combinations(sites, 2):
            if not all(s in ea.index and s in eb.index for s in (s1, s2)):
                continue
            da, db = ea[s1] - ea[s2], eb[s1] - eb[s2]
            pair_rows.append(dict(surface=surf, model_a=ma, model_b=mb, site1=s1, site2=s2,
                                  diff_a=da, diff_b=db, abs_diff_of_diffs=abs(da - db),
                                  opposite=bool(np.sign(da) != np.sign(db)),
                                  clear=bool(np.sign(da) != np.sign(db) and abs(da) > ORDER_EV and abs(db) > ORDER_EV),
                                  either_gt=bool(abs(da) > ORDER_EV or abs(db) > ORDER_EV)))
pairs = pd.DataFrame(pair_rows)
pairs.to_csv(OUT / "site_pair_agreement.csv", index=False, float_format="%.4f")

# ---------------- printout ----------------
pd.set_option("display.width", 200, "display.max_columns", 20, "display.float_format", lambda v: f"{v:8.3f}")
print("Bulk Au lattice constant of each model (start 4.16 A):")
print(pd.read_csv(RELAX / "bulk.csv").to_string(index=False))
print("\nAdsorption energy of the best orientation per site (eV, negative = bound), no D3:")
print(wide)
print("\nStatus of the picks (site_changed: acetylene left the intended site class in every orientation):")
print(best.pivot_table(index=["surface", "site"], columns="model", values="status", aggfunc="first", sort=False)[models].to_string())
print("\nStructures not converged:", int((~ads.converged).sum()), "of", len(ads),
      "| ended physisorbed (closest C-Au above %.1f A):" % PHYSI_A, int(ads.physisorbed.sum()))
summary = dict(n_structures=len(ads), n_not_converged=int((~ads.converged).sum()),
               n_physisorbed=int(ads.physisorbed.sum()), n_site_changed_picks=int((best.status == "site_changed").sum()))
if len(pairs):
    agg = pairs.groupby(["model_a", "model_b"]).agg(
        pairs=("opposite", "size"), opposite_sign=("opposite", "sum"), clear_disagreement=("clear", "sum"),
        either_gt_threshold=("either_gt", "sum"), mean_abs_diff_of_diffs_eV=("abs_diff_of_diffs", "mean"))
    print(f"\nSite pairs ordered differently by two models (threshold {ORDER_EV:.2f} eV):")
    print(agg.to_string())
    agg.to_csv(OUT / "site_pair_agreement_summary.csv", float_format="%.4f")
    summary["clear_disagreements_total"] = int(agg.clear_disagreement.sum())
(OUT / "summary.json").write_text(json.dumps(summary, indent=1))

# ---------------- figure ----------------
surfaces = list(dict.fromkeys(best.surface))
fig, axes = plt.subplots(1, len(surfaces), figsize=(4.6 * len(surfaces), 3.8), sharey=True)
for ax, surf in zip(np.atleast_1d(axes), surfaces):
    sub = best[best.surface == surf]
    sites = list(dict.fromkeys(sub.site))
    for k, mname in enumerate(models):
        s = sub[sub.model == mname].set_index("site").reindex(sites)
        x = np.arange(len(sites)) + (k - (len(models) - 1) / 2) * 0.12
        ax.scatter(x, s.E_ads_eV, color=COLOURS.get(mname, "k"), s=34, label=mname, zorder=3)
    ax.set_xticks(range(len(sites)))
    ax.set_xticklabels(sites, rotation=30, ha="right", fontsize=8)
    ax.set_title(surf)
    ax.grid(axis="y", color="0.9", zorder=0)
np.atleast_1d(axes)[0].set_ylabel("E_ads of C2H2 (eV), no D3")
np.atleast_1d(axes)[-1].legend(fontsize=7, frameon=False)
fig.suptitle("Tier 1: foundation models only, no DFT. Spread between models is not accuracy.", fontsize=9)
fig.tight_layout()
fig.savefig(OUT / "adsorption_by_site.png", dpi=200)
print(f"\nwrote tables and figure to {OUT}")
