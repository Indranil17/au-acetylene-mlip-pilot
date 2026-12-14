# qe_inputs: Quantum ESPRESSO inputs, as used

One folder per batch. Inside each batch folder there is one folder per run code (`b3`, `b4`, ...) holding the calculations (`<name>/pw.in`). The runs were done outside this repository; the raw outputs are in [../qe_outputs/](../qe_outputs/README.md).

| Folder | Batch | Run codes | Written by |
|---|---|---|---|
| `r26y_b3b4` | B | b3, b4 | [../scripts/08_stage_batch_b.py](../scripts/08_stage_batch_b.py) |
| `r26y_b5b7` | C | b5 to b7 | [../scripts/10_stage_batch_c.py](../scripts/10_stage_batch_c.py) |
| `r26y_b8b10` | D | b8 to b10 | [../scripts/12_stage_batch_d.py](../scripts/12_stage_batch_d.py) |
| `r26y_b11b15` | E | b11 to b15 (b15 was never run) | [../scripts/16_stage_batch_e.py](../scripts/16_stage_batch_e.py) |
| `r26y_b16b18` | G | b16 to b18 | [../scripts/19_stage_batch_g.py](../scripts/19_stage_batch_g.py) |
| `r26y_b19b20` | F | b19, b20 | [../scripts/22_stage_batch_f.py](../scripts/22_stage_batch_f.py) |
| `r26y_b22` | I (continuation of G) | b22 | [../scripts/25_stage_batch_i.py](../scripts/25_stage_batch_i.py) |
| `r26y_b23b26` | J | b23 to b26 | [../scripts/26_stage_batch_j.py](../scripts/26_stage_batch_j.py) |
| `r26y_b27b30` | K | b27 to b30 | [../scripts/28_stage_batch_k.py](../scripts/28_stage_batch_k.py) |
| `r26y_b31b36` | k-point test | b31 to b36 | [../scripts/29_stage_ktest.py](../scripts/29_stage_ktest.py) |

The inputs of the test cell and of Batch A (scripts 03 and 06) are not in this repository; those two stage scripts are kept as a record of what was written, and the inputs that came back with the outputs are in `qe_outputs/`.

The pseudopotentials are not in this repository (see [../docs/PROVENANCE.md](../docs/PROVENANCE.md)). The folder names `r26y` and the run codes `r26b<N>` are neutral labels.
