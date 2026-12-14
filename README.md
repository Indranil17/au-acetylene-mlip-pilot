# Do MACE foundation models rank acetylene sites on gold? A small PBE benchmark

Four MACE foundation-model variants (MP-0, MPA-0, and two heads of MH-1) are compared with PBE (Quantum ESPRESSO) for one acetylene molecule on Au(111) and Au(211). The question is narrow: can a model order adsorption sites the way PBE does, and where does it fail? The failure case was written down before any DFT number existed. Every number below is recomputed from the raw Quantum ESPRESSO outputs in [qe_outputs/](qe_outputs/) by [checks/check_report.py](checks/check_report.py) (195 checks, 0 failed). Those checks test arithmetic, parsing and bookkeeping. They do not test whether PBE, D3 or a MACE model is right for gold. The limits are listed [below](#limits) and again with each claim in [CLAIMS.md](CLAIMS.md).

![Three panels. A: adsorption energy along the Au(111) path from physisorbed to bonded acetylene, PBE and four models. B: model minus PBE adsorption energy at eight Au(211) structures. C: ratio of the rms error in site-to-site differences to the rms difference, with the number of pairs ordered wrongly.](figures/fig_pilot.png)

## Start here

| If you want to... | Open |
|---|---|
| see each claim with its verdict, evidence and what is not claimed | [CLAIMS.md](CLAIMS.md) |
| read the batch-by-batch record (sections 1 to 16) | [docs/RESULTS.md](docs/RESULTS.md) |
| find which script, input folder, raw output and table belong to one batch | [docs/BATCH_INDEX.md](docs/BATCH_INDEX.md) |
| re-run the independent recomputation of every number | [checks/check_report.py](checks/check_report.py) (see [Reproducing](#reproducing)) |
| look at a raw Quantum ESPRESSO input and output | [qe_outputs/](qe_outputs/README.md) |
| see where the pseudopotentials and model weights come from | [docs/PROVENANCE.md](docs/PROVENANCE.md) |

## What was asked, and the rule set in advance

For acetylene on Au(111) and Au(211), do MP-0, MPA-0 and MH-1 (heads `omat_pbe` and `oc20_usemppbe`) agree with PBE about where acetylene binds and how strongly, and above all do they order the sites correctly?

Metrics, fixed before any DFT number was seen:

1. Force RMSE on Au atoms and on C and H atoms, model against PBE. Flag at 100 meV/Å.
2. Adsorption-energy error per site, with the mean offset reported on its own. Flag at 0.10 eV.
3. Error in the site-to-site differences within a surface, offset removed. Reported as the ratio of the rms error in the differences to the rms of the differences themselves.
4. Pairs of sites whose PBE energies differ by more than 50 meV: how many the model orders wrongly, listed one by one (no rank correlation on a handful of sites).
5. Gas-phase C2H2 error, reported separately because it enters every adsorption energy.
6. Model-to-model spread is reported but never read as accuracy (the models share training data).

Failure case: **a ratio above 1 in metric 3** means the model cannot compare the sites, and the next step would be fine-tuning on a small DFT set (not done).

## Findings, with their conditions

All numbers: PBE without dispersion as the reference, Quantum ESPRESSO 7.5, PAW pslibrary 1.0.0, 50/400 Ry, one slab per facet, one acetylene, Au(211) k-mesh 7x6x1, eight Au(211) structures that began as MH-1 `omat_pbe` minima and were then relaxed in PBE.

- **MH-1 `omat_pbe`** is within 0.076 eV of PBE at all eight Au(211) structures and orders all 23 pairs that PBE separates by more than 0.05 eV correctly (ratio 0.15).
- **MP-0 and MPA-0** overbind bonded acetylene by 0.36 to 1.35 eV (Au(211)) and 1.16 to 1.28 eV (Au(111)). Their ratios over the eight structures are 2.52 and 1.72, so both meet the failure case. For MPA-0 the ratio is 0.81 over the six bonded structures alone: its failure is the step between bonded and weakly bound structures, not the ordering among bonded sites.
- **MH-1 `oc20_usemppbe`**: mean error +0.19 eV, ratio 0.40, 2 of 23 pairs ordered wrongly. Most of the offset is shared between sites. The words used for this model depend on the reference convention (see claim 6).
- **Au(111), physisorbed to bonded**: along a nine-image path (PBE single points at MH-1 geometries, not an NEB) PBE rises by 0.26 eV; MH-1 `omat_pbe` 0.20, MH-1 `oc20` 0.40, MP-0 0.04, MPA-0 0.00.

What went against the expectations written beforehand:

- My k-point rule was not met. Going from 7x6 to 13x11 changes E_ads by 20 meV and 7 meV on the two structures tested. No reading changes at 13x11.
- PBE relaxation of the MH-1 structures lowered E_ads by only 0.005 to 0.028 eV (expected 0.03 to 0.12 eV). The reason is a conjecture, not a finding.
- One structure (`s211_8`) moved to a different minimum under PBE.
- The pre-set comparison of bonded against physisorbed acetylene under D3 returned no verdict: one physisorbed start ended at C–Au 2.885 Å, in the gap between my two definitions, and I did not move the boundary.

## Limits

- PBE is the reference, not experiment. A model that matches PBE inherits PBE's errors for gold and for acetylene.
- Metallic gold, one slab per facet (Au(111) p(3x3), four layers; Au(211) as built in [scripts/00_build_sites.py](scripts/00_build_sites.py)), one molecule, no coverage, temperature, solvent, gas pressure or barriers.
- The eight Au(211) structures began as MH-1 `omat_pbe` minima. This favours that model, though PBE relaxation changed E_ads by at most 0.03 eV.
- Eight structures give 28 pairs. These are observations, not statistics.
- Cationic Au species and nanoparticles were not run, and nor were reaction intermediates.
- Site names are the builder's start labels, not results.

Not done: Au38, a PBE NEB, a physisorbed-bridge relaxation with D3, a D3-relaxed Au(211), thicker slabs, other coverages, fine-tuning.

## Repository map

Seven folders, each with one job. Data folders have a README with an index.

| Path | What it is |
|---|---|
| [CLAIMS.md](CLAIMS.md) | each claim with its verdict, evidence, wording and what is not claimed; the attacks I ran on my own headline |
| [docs/](docs/) | [RESULTS.md](docs/RESULTS.md) (batch-by-batch record, sections 1 to 16), [BATCH_INDEX.md](docs/BATCH_INDEX.md) (one row per batch: scripts, inputs, raw outputs, tables), [PROVENANCE.md](docs/PROVENANCE.md) (pseudopotentials and model weights) |
| [scripts/](scripts/) | the numbered pipeline `00` to `32`: model-only steps, `stage_*` (write Quantum ESPRESSO inputs), `compare_*` (read the outputs and compare with the models) |
| [checks/](checks/README.md) | `check_report.py` (195 checks on every number quoted here) and 13 per-batch checks (562 checks) |
| [qe_inputs/](qe_inputs/README.md) | Quantum ESPRESSO inputs (`pw.in`) as used, one folder per batch (run codes `r26b3` to `r26b36`) |
| [qe_outputs/](qe_outputs/README.md) | raw `pw.in` and `pw.out` of every PBE run, as fetched |
| [results/](results/README.md) | tables (csv, json), structures (extxyz) and check logs, numbered in pipeline order |
| [figures/](figures/) | `fig_pilot.png` and `make_figure.py`, which draws it from `results/18_report_check/report_numbers.json` |

Also at the top level: [requirements.txt](requirements.txt) and `.gitignore`. The weights, the pseudopotentials and `weights/` are not in the repository (see [docs/PROVENANCE.md](docs/PROVENANCE.md)).

## Pipeline

All scripts take their paths from their own location, so they run from any working directory. "Laptop" means a CPU-only machine. "DFT" means the Quantum ESPRESSO runs, which were done outside this repository; the `stage_*` scripts only write the inputs.

| Step | Script | What it does | Where it runs |
|---|---|---|---|
| 0 | [00_build_sites.py](scripts/00_build_sites.py) | builds the Au(111) and Au(211) slabs and 24 acetylene start geometries | laptop |
| 1 | [01_relax_models.py](scripts/01_relax_models.py) | relaxes every start with each MACE model | laptop |
| 2 | [02_tabulate.py](scripts/02_tabulate.py), [04_height_scan.py](scripts/04_height_scan.py) | adsorption energies, spread between the models, rigid height scan | laptop |
| 3 | `03`, `06`, `08`, `10`, `12`, `16`, `19`, `22`, `25`, `26`, `28`, `29` (`*_stage_*.py`) | write the Quantum ESPRESSO inputs into [qe_inputs/](qe_inputs/) | laptop |
| 4 | Quantum ESPRESSO 7.5, PBE (and D3(BJ) where stated) | the DFT runs | DFT |
| 5 | `05`, `07`, `09`, `11`, `13`, `17`, `20`, `23`, `27`, `30`, `31` (`*_compare_*.py`) | read [qe_outputs/](qe_outputs/), compare PBE with the four models, write [results/](results/) | laptop |
| 6 | [14](scripts/14_d3_at_relaxed_bonded.py), [15](scripts/15_models_at_pbe_bonded.py), [18](scripts/18_au211_mh1_starts.py), [21](scripts/21_neb_mh1.py) | model-only side steps: D3 added with torch-dftd, models at the PBE bonded structures, Au(211) starts, MH-1 NEB path | laptop |
| 7 | [32_combine_au211_eight.py](scripts/32_combine_au211_eight.py) | combines the eight relaxed Au(211) structures | laptop |
| 8 | [checks/check_batch_*.py](checks/) and others | per-batch re-parse of the raw outputs (562 checks) | laptop |
| 9 | [checks/check_report.py](checks/check_report.py) | recomputes every number of the report by a different route (195 checks) | laptop |
| 10 | [figures/make_figure.py](figures/make_figure.py) | draws the figure above from the recomputed numbers | laptop |

The mapping from each batch to its scripts, folders and tables is in [docs/BATCH_INDEX.md](docs/BATCH_INDEX.md).

## Reproducing

- Python 3.11 with the versions in [requirements.txt](requirements.txt) (ASE 3.29.0, mace-torch 0.3.16, torch 2.13.0 on CPU, torch-dftd 0.5.3). CPU is enough.
- Model weights are not in this repository: see [docs/PROVENANCE.md](docs/PROVENANCE.md) for the MACE release files and put MPA-0 in `weights/`; MP-0 and MH-1 are read from the MACE cache. The weights are unpickled, so run the scripts in isolated mode: `python -I checks/check_report.py`.
- Pseudopotentials are not in this repository either (sources and sha256 in [docs/PROVENANCE.md](docs/PROVENANCE.md)).
- The staging scripts are a record of what ran, not a portable workflow. `checks/check_report.py` needs only the raw outputs in `qe_outputs/`, the stored MH-1 structures in `results/` and the models.
- Run order for the model-only part: `scripts/00_build_sites.py`, `scripts/01_relax_models.py`, `scripts/02_tabulate.py`. The DFT batches were staged with the `stage_*` scripts, run outside this repository, and compared with the `compare_*` scripts.
- The `manifest_*.csv` files of every batch sit in `results/06_batchB/`, the folder that Batch B's stage script first wrote to.

## Author

Indranil Saha, December 2026. Every number reported here is recomputed from the raw outputs by `checks/check_report.py`; the claims and their limits are in [CLAIMS.md](CLAIMS.md).
