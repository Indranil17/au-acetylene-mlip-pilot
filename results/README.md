# results: tables, structures and logs

Everything the scripts computed from the raw outputs: csv and json tables, extxyz structures, a few png plots and one log. The folders are numbered in the order of the pipeline. A folder is written by one script (the second column) and read by the later scripts and checks that need it. The batch-by-batch table is [../docs/BATCH_INDEX.md](../docs/BATCH_INDEX.md).

| Folder | Written by | What is in it |
|---|---|---|
| `00_structures_v2` | [00](../scripts/00_build_sites.py) | the Au(111) and Au(211) slabs and the 24 acetylene start geometries (`structures.extxyz`, `index.csv`) |
| `01_relax` | [01](../scripts/01_relax_models.py), [02](../scripts/02_tabulate.py) | each model's relaxed structures, `energies.csv`, bulk lattice constants |
| `02_tables` | [02](../scripts/02_tabulate.py) | adsorption energies by site and model (csv, one png) |
| `03_height_scan` | [04](../scripts/04_height_scan.py) | the rigid height scan over Au(111) per model |
| `04_dft_test` | [05](../scripts/05_compare_test_cell.py) | test cell: Quantum ESPRESSO against the four models |
| `05_batchA` | [07](../scripts/07_compare_batch_a.py) | Batch A: scans and relaxations against the models |
| `06_batchB` | [09](../scripts/09_compare_batch_b.py) and every stage script | Batch B comparison, and the `manifest_*.csv` of every batch (what each stage script wrote and what each job should contain) |
| `07_batchC` | [11](../scripts/11_compare_batch_c.py) | PBE relaxed from the models' bonded geometries |
| `08_batchD` | [13](../scripts/13_compare_batch_d.py), [14](../scripts/14_d3_at_relaxed_bonded.py) | PBE+D3 single points; the torch-dftd D3 estimate (not a Quantum ESPRESSO result) |
| `09_models_at_bonded` | [15](../scripts/15_models_at_pbe_bonded.py) | the four models at, and relaxed from, the PBE bonded structures |
| `10_batchE` | [17](../scripts/17_compare_batch_e.py) | PBE+D3 relaxations and the models with D3 added |
| `11_au211` | [18](../scripts/18_au211_mh1_starts.py) | MH-1 `omat_pbe` minima on Au(211), the starts of Batch G |
| `12_batchG` | [20](../scripts/20_compare_batch_g.py) | Batch G as of 3 December: the clean Au(211) slab had not converged |
| `12_batchG_b22` | [20](../scripts/20_compare_batch_g.py) with b22 | Batch G completed: Au(211) adsorption energies at the eight MH-1 structures |
| `13_batchJ` | [27](../scripts/27_compare_batch_j.py) | PBE relaxations of four Au(211) structures |
| `13_neb` | [21](../scripts/21_neb_mh1.py) | the MH-1 NEB path on Au(111) bridge (model only) |
| `14_batchF` | [23](../scripts/23_compare_batch_f.py) | PBE and PBE+D3 along that path |
| `15_batchK` | [31](../scripts/31_compare_batch_k.py) | PBE relaxations of the other four Au(211) structures |
| `16_ktest` | [30](../scripts/30_compare_ktest.py) | the k-point test |
| `17_au211_eight` | [32](../scripts/32_combine_au211_eight.py) | the eight relaxed Au(211) structures combined |
| `18_report_check` | [checks/check_report.py](../checks/check_report.py) | `report_numbers.json` (every number the report quotes), the recomputed tables and `check_report.log` |

The two numbers that go into the figure and the report are in `18_report_check/report_numbers.json`; [../figures/make_figure.py](../figures/make_figure.py) reads nothing else.

The path column of `06_batchB/manifest_d3_relax_b11b15.csv` was written as `cluster_results\...` when the repository was flat. It now reads `qe_outputs/...` so that [../checks/check_batch_e.py](../checks/check_batch_e.py) finds the files in the new layout. No other table was changed.
