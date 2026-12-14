# qe_outputs: raw Quantum ESPRESSO runs, as fetched

Every PBE and PBE+D3 run behind the numbers in this repository. Each calculation is one folder with its `pw.in` (the input) and `pw.out` (the output Quantum ESPRESSO printed). Nothing here was edited. Each folder below is one fetch of outputs; the compare and check scripts open them by these names, so the names stay.

Only calculations with both files are kept. One edit was made to the raw files: sixteen MPI-library warning lines (`UCX ERROR rdma_create_event_channel failed`, each naming the compute node) were removed from the top of `r26y_fetch9/b23/s211_1_r/pw.out`. They are not Quantum ESPRESSO output; nothing else in any raw file was changed. The batch-by-batch table with scripts and result tables is [../docs/BATCH_INDEX.md](../docs/BATCH_INDEX.md).

| Folder | Batch | Run codes | Calculation folders inside |
|---|---|---|---|
| `test_cell_v2` | test cell | not coded | `ads_*`, `clean_*`, `gas_*` at two cutoffs and two k meshes |
| `batchA_fetch1` | A, first fetch | not coded | `relax_*` and `scan_*` (top, bridge, hcp) |
| `batchA_fetch2` | A, second fetch | not coded | `scan_*` |
| `batchA_fetch3` | A, third fetch: the relaxations, the clean slab and the gas used as PBE references | not coded | `relax_top`, `relax_bridge`, `relax_hcp` |
| `batchA_fetch4_r26y` | A, re-run top-site scan heights 3.0, 3.4, 4.0, 5.0 Å | b1, b2 | `scan_top` |
| `r26y_fetch2` | B | b3, b4 | `b3`, `b4` |
| `r26y_fetch3` | C | b5 to b7 | `b5`, `b6`, `b7` |
| `r26y_fetch4` | D | b8 to b10 | `b8`, `b9`, `b10` |
| `r26y_fetch5` | E | b11 to b14 | `b11` to `b14` |
| `r26y_fetch6` | G | b16 to b18 | `b16`, `b17`, `b18` |
| `r26y_fetch7` | F | b19, b20 | `b19`, `b20` |
| `r26y_fetch8` | G continuation (I) | b22 | `b22` |
| `r26y_fetch9` | J | b23 to b26 | `b23` to `b26` |
| `r26y_fetch10` | K | b27 to b30 | `b27` to `b30` |
| `r26y_fetch11` | k-point test | b31 to b36 | `b31` to `b36` |

The fifth job of E (`b15`) was staged and never run, so it has no folder here; its input is in [../qe_inputs/](../qe_inputs/README.md).

Settings that all runs share: Quantum ESPRESSO 7.5, PBE with PAW pslibrary 1.0.0 pseudopotentials, 50 and 400 Ry cutoffs, Marzari-Vanderbilt smearing of 0.01 Ry, dipole correction along z. The settings that differ (D3, k mesh, relaxation or single point) are in each `pw.in` and in [../docs/RESULTS.md](../docs/RESULTS.md).
