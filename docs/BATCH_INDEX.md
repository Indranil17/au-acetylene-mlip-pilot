# Batch index

One row per step of the pilot, in the order it was done. Use it to go from a result to the files behind it, or the other way. Folder names are the ones in this repository. A batch is a group of Quantum ESPRESSO jobs run together; run codes are written `b3` here and `r26b3` in the job names.

How to read a row: the **stage** script wrote the inputs in `qe_inputs/`; the jobs ran outside this repository; the raw outputs came back into `qe_outputs/`; the **compare** script read them and wrote `results/`; the **check** script re-parsed the same outputs by a second route. [../CLAIMS.md](../CLAIMS.md) says which claim rests on which row.

## DFT batches

| Batch | What was run (PBE unless stated) | Run codes | Stage script | Inputs in `qe_inputs/` | Raw outputs in `qe_outputs/` | Compare script | Check script | Tables in `results/` | [RESULTS.md](RESULTS.md) |
|---|---|---|---|---|---|---|---|---|---|
| Test cell | cutoff and k-point pre-flight on a small cell | not coded | [03](../scripts/03_stage_qe_test.py) | `v2` (not in this repository) | `test_cell_v2` | [05](../scripts/05_compare_test_cell.py) | [check_dft_test](../checks/check_dft_test.py) | `04_dft_test` | setup |
| A | Au(111) + C2H2: rigid height scans at top, bridge and hcp, PBE relaxations of the three sites, relaxed clean slab and gas | b1, b2 re-ran the top-site heights | [06](../scripts/06_stage_batch_a.py) | `batchA` (not in this repository) | `batchA_fetch1`, `batchA_fetch2`, `batchA_fetch3`, `batchA_fetch4_r26y` | [07](../scripts/07_compare_batch_a.py) | [check_batch_a](../checks/check_batch_a.py) | `05_batchA` | 1 to 4 |
| B | single points at the models' own relaxed minima | b3, b4 | [08](../scripts/08_stage_batch_b.py) | `r26y_b3b4` | `r26y_fetch2` | [09](../scripts/09_compare_batch_b.py) | [check_batch_b](../checks/check_batch_b.py) | `06_batchB` | 5 |
| C | relaxations from the models' bonded geometries | b5 to b7 | [10](../scripts/10_stage_batch_c.py) | `r26y_b5b7` | `r26y_fetch3` | [11](../scripts/11_compare_batch_c.py) | [check_batch_c](../checks/check_batch_c.py) | `07_batchC` | 6 |
| D | PBE+D3(BJ) single points | b8 to b10 | [12](../scripts/12_stage_batch_d.py) | `r26y_b8b10` | `r26y_fetch4` | [13](../scripts/13_compare_batch_d.py) | [check_batch_d](../checks/check_batch_d.py) | `08_batchD` | 7 |
| E | PBE+D3(BJ) relaxations: two bonded, two physisorbed structures and the references (`b15` was staged and never run) | b11 to b14 | [16](../scripts/16_stage_batch_e.py) | `r26y_b11b15` | `r26y_fetch5` | [17](../scripts/17_compare_batch_e.py) | [check_batch_e](../checks/check_batch_e.py) | `10_batchE` | 10 |
| F | PBE and PBE+D3 single points along the MH-1 path, physisorbed to bonded, Au(111) bridge | b19, b20 | [22](../scripts/22_stage_batch_f.py) | `r26y_b19b20` | `r26y_fetch7` | [23](../scripts/23_compare_batch_f.py) | [check_batch_f](../checks/check_batch_f.py) | `14_batchF` | 9 |
| G | PBE bulk Au lattice constant, clean Au(211), eight single points at MH-1 Au(211) structures | b16 to b18 | [19](../scripts/19_stage_batch_g.py) | `r26y_b16b18` | `r26y_fetch6` | [20](../scripts/20_compare_batch_g.py) | [check_batch_g](../checks/check_batch_g.py) | `12_batchG` | 11 |
| I (G continuation) | continuation of the clean Au(211) relaxation, which had stopped at its time limit | b22 | [25](../scripts/25_stage_batch_i.py) | `r26y_b22` | `r26y_fetch8` | [20](../scripts/20_compare_batch_g.py) with b22 | [check_batch_g](../checks/check_batch_g.py) | `12_batchG_b22` | 12 |
| J | PBE relaxations of four Au(211) structures (`s211_1`, `2`, `5`, `6`) | b23 to b26 | [26](../scripts/26_stage_batch_j.py) | `r26y_b23b26` | `r26y_fetch9` | [27](../scripts/27_compare_batch_j.py) | [check_batch_j](../checks/check_batch_j.py) | `13_batchJ` (and `13_batchJ_interim_3of4`, the table when three of four had finished) | 13 |
| K | PBE relaxations of the other four (`s211_3`, `4`, `7`, `8`) | b27 to b30 | [28](../scripts/28_stage_batch_k.py) | `r26y_b27b30` | `r26y_fetch10` | [31](../scripts/31_compare_batch_k.py) | [check_batch_k](../checks/check_batch_k.py) | `15_batchK` | 14 |
| k-test | Au(211), 7x6x1 against 10x8x1 and 13x11x1 k meshes | b31 to b36 | [29](../scripts/29_stage_ktest.py) | `r26y_b31b36` | `r26y_fetch11` | [30](../scripts/30_compare_ktest.py) | [check_ktest](../checks/check_ktest.py) | `16_ktest` | 15 |

Batch A's re-run top-site heights 3.0, 3.4, 4.0 and 5.0 Å (run codes b1 and b2) are in `batchA_fetch4_r26y`. Script 07 reads every `batchA_fetch*` folder, newest first.

## Steps without Quantum ESPRESSO

| Step | What it does | Script | Tables in `results/` | Check script | [RESULTS.md](RESULTS.md) |
|---|---|---|---|---|---|
| Tier 1: surfaces and start geometries | builds the slabs and 24 acetylene starts | [00](../scripts/00_build_sites.py) | `00_structures_v2` | [check_pilot](../checks/check_pilot.py) | none |
| Tier 1: model relaxations | each model relaxes every start | [01](../scripts/01_relax_models.py), [02](../scripts/02_tabulate.py) | `01_relax`, `02_tables`, `logs` | [check_pilot](../checks/check_pilot.py) | none |
| Tier 1: height scan | rigid C2H2 scan over Au(111), per model | [04](../scripts/04_height_scan.py) | `03_height_scan` | none | 1 to 4 |
| D3 added to the three PBE bonded structures | torch-dftd estimate, not a Quantum ESPRESSO result | [14](../scripts/14_d3_at_relaxed_bonded.py) | `08_batchD/d3_at_relaxed_bonded.csv` | none | 7 |
| The four models at the PBE bonded structures | single points and relaxations, no DFT | [15](../scripts/15_models_at_pbe_bonded.py) | `09_models_at_bonded` | [check_models_bonded](../checks/check_models_bonded.py) | 8 |
| MH-1 NEB path, Au(111) bridge | model-only path whose images became Batch F | [21](../scripts/21_neb_mh1.py) | `13_neb` | none | 8 and 9 |
| Au(211) starts | MH-1 `omat_pbe` relaxed from builder and MP-0 geometries; the structures of Batch G | [18](../scripts/18_au211_mh1_starts.py) | `11_au211` | none | 11 |
| The eight Au(211) structures combined | Batches J and K together | [32](../scripts/32_combine_au211_eight.py) | `17_au211_eight` | [check_report](../checks/check_report.py) | 16 |
| Recomputation of every number in the report | regular expressions on the raw outputs, hand-built geometries, CODATA constants, models re-evaluated | [check_report](../checks/check_report.py) | `18_report_check` | itself, 195 checks | 16 |
| The figure | drawn only from `18_report_check/report_numbers.json` | [make_figure](../figures/make_figure.py) | [fig_pilot.png](../figures/fig_pilot.png) | none | none |

## Counts

| Check script | Passed | Failed |
|---|---|---|
| `check_report.py` | 195 | 0 |
| the 13 per-batch scripts together | 562 | 0 |

The per-batch figures are in [../checks/README.md](../checks/README.md) and in the Status line of [RESULTS.md](RESULTS.md). `check_batch_g.py` run with its default settings reports the state of 3 December: 42 passed and 2 failed, the two failures being the fact that the clean Au(211) slab of b16 had not converged. With the continuation b22 it reports 60 passed, 0 failed:

```bash
OUT_DIR=results/12_batchG_b22 CLEAN_PW=qe_outputs/r26y_fetch8/b22/c211_clean_c/pw.out \
  CLEAN_PW_IN=qe_inputs/r26y_b22/b22/c211_clean_c/pw.in python -I checks/check_batch_g.py
```

The 562 counts the b22 run.
