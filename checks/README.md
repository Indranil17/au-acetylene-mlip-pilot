# checks: independent recomputation

Fourteen scripts. Each one re-reads the raw Quantum ESPRESSO outputs by a route that does not use the compare script it checks, and exits with code 1 if any check fails. The per-batch scripts re-parse with ASE and, for the dispersion term, with torch-dftd. `check_report.py` uses regular expressions, hand-built geometries and CODATA constants, and re-evaluates the models. What the checks can and cannot show is stated at the top of each script and in [../CLAIMS.md](../CLAIMS.md): they test arithmetic, parsing and bookkeeping, not whether PBE, D3 or a MACE model is right for gold.

| Script | What it checks | Passed | Failed | Needs |
|---|---|---|---|---|
| [check_report.py](check_report.py) | every number quoted in the report, from the raw outputs | 195 | 0 | the four models |
| [check_pilot.py](check_pilot.py) | the model-only numbers (surfaces, start geometries, model energies) | 17 | 0 | models |
| [check_dft_test.py](check_dft_test.py) | the test cell | 25 | 0 | |
| [check_batch_a.py](check_batch_a.py) | Batch A | 84 | 0 | |
| [check_batch_b.py](check_batch_b.py) | Batch B | 32 | 0 | |
| [check_batch_c.py](check_batch_c.py) | Batch C | 24 | 0 | |
| [check_batch_d.py](check_batch_d.py) | Batch D | 51 | 0 | |
| [check_batch_e.py](check_batch_e.py) | Batch E | 36 | 0 | |
| [check_models_bonded.py](check_models_bonded.py) | the four models at the PBE bonded structures | 33 | 0 | models |
| [check_batch_f.py](check_batch_f.py) | Batch F | 37 | 0 | models, torch-dftd |
| [check_batch_g.py](check_batch_g.py) | Batch G with the continuation b22 (see below) | 60 | 0 | torch-dftd |
| [check_batch_j.py](check_batch_j.py) | Batch J | 50 | 0 | torch-dftd |
| [check_batch_k.py](check_batch_k.py) | Batch K | 50 | 0 | torch-dftd |
| [check_ktest.py](check_ktest.py) | the k-point test | 63 | 0 | |

The thirteen per-batch scripts add up to 562 passed, 0 failed; `check_report.py` adds 195. The model weights are described in [../docs/PROVENANCE.md](../docs/PROVENANCE.md). Run the scripts in isolated mode (`python -I checks/<script>.py`), because the weights are unpickled.

`check_batch_g.py` has two modes. With its default settings it reads the state of 3 December, when the clean Au(211) slab of b16 had not converged, and reports 42 passed and 2 failed (the two failures are that fact). With the continuation b22 it reports 60 passed, 0 failed:

```bash
OUT_DIR=results/12_batchG_b22 CLEAN_PW=qe_outputs/r26y_fetch8/b22/c211_clean_c/pw.out \
  CLEAN_PW_IN=qe_inputs/r26y_b22/b22/c211_clean_c/pw.in python -I checks/check_batch_g.py
```
