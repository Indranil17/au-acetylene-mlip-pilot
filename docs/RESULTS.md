# Batch A results: PBE (Quantum ESPRESSO) against four MACE models, Au(111) + C2H2

Status: computed and bookkeeping-checked with independent ASE re-parses (`checks/check_batch_a.py` 84 passed, `checks/check_batch_b.py` 32, `checks/check_batch_c.py` 24, `checks/check_batch_d.py` 51, `checks/check_batch_f.py` 37, `checks/check_batch_e.py` 36, all 0 failed). Sections 1 to 5 are Batches A and B; section 6 is Batch C (PBE relaxed from the bonded geometries), section 7 is Batch D (PBE+D3), section 8 the models at the PBE bonded structures, section 9 Batch F (path), section 10 Batch E (PBE+D3 relaxations), section 11 Batch G (Au(211) and bulk; state of 3 Dec: the clean Au(211) slab had not converged, `checks/check_batch_g.py` 42 passed and 2 failed, the two failures being that fact), section 12 Batch G completed by the continuation b22 (clean slab converged, Au(211) E_ads available, `checks/check_batch_g.py` with b22: 60 passed, 0 failed), section 13 Batch J (PBE relaxations of four Au(211) structures, all four converged; `checks/check_batch_j.py`: 50 passed, 0 failed). UPDATE 7 Dec 2026: section 14 is Batch K (PBE relaxations of the other four Au(211) structures, all four converged; `checks/check_batch_k.py` 50 passed, 0 failed), section 15 the k-point test (`checks/check_ktest.py` 63 passed, 0 failed; the pre-set rule was NOT met), section 16 the eight structures combined and an independent recomputation of every number of the report from the raw QE outputs (`checks/check_report.py`, 195 checks, 0 failed, 88 raw files parsed), including a stress test of the site-ranking ratio. All 13 per-batch scripts rerun on 7 Dec: 562 checks passed, 0 failed. Claims and wording: `CLAIMS.md`; report: the two-page summary report and `.pdf`. Nothing here says which model is right in general; it says what PBE gives in this one setup and where each model departs from it. Use of any number outside this folder follows the claims check.

## Setup that every number below depends on

- One slab: Au(111), 3x3 cell, 4 layers (36 Au, bottom 2 layers fixed, 18 atoms), one C2H2 molecule, molecule axis in the para orientation, three sites (top, bridge, hcp).
- PBE, Quantum ESPRESSO 7.5-optimized, PAW pslibrary 1.0.0, 50/400 Ry (converged to 0.6 meV in E_ads at one geometry), Marzari-Vanderbilt smearing 0.01 Ry, dipole correction, k 6x6x1, **no dispersion correction**.
- Relaxations: BFGS from the builder start geometries, force threshold 1e-3 Ry/bohr (25.7 meV/A per component). These are local minima from one start per site, not a global search.
- Models: MACE MP-0 medium, MPA-0 medium, MH-1 with heads omat_pbe and oc20_usemppbe, float64, CPU, evaluated at the same geometries.
- E_ads = E(slab + C2H2) - E(clean slab) - E(gas), clean slab and gas relaxed in PBE (5 and 2 BFGS steps).

## 1. PBE relaxations from the Batch A starts: a physisorbed LOCAL minimum (see the correction in section 5)

| Site | PBE relaxed E_ads (eV) | BFGS steps | Closest C-Au (A) | C-C (A) |
|---|---|---|---|---|
| top | -0.039 | 28 | 3.51 | 1.208 |
| bridge | -0.028 | 31 | 3.86 | 1.207 |
| hcp | -0.029 | 32 | 3.93 | 1.207 |

All three converged; the molecule stays at 3.5 to 3.9 A with a gas-like C-C bond (no Au contact below 2.8 A). The rigid height scan agrees (grid minimum -0.039 eV at 3.4 A for top, -0.026 eV at 4.0 A for bridge and hcp). Site-to-site differences are at most 0.011 eV, below the 0.05 eV threshold set for the ordering metric, so that metric has 0 pairs to test on flat Au(111). CORRECTION (2 Dec 2026, after Batch B): these are local minima reached from one start per site (start E_ads +0.12 top, +0.24 bridge, +0.22 hcp eV, i.e. short repulsive heights). Batch B shows PBE energies of -0.10 to -0.15 eV at the model-relaxed bonded geometries, lower than these, so "PBE binds acetylene by only 0.03 to 0.04 eV on flat Au(111)" is NOT a statement about the surface; it holds only for this physisorbed minimum. No dispersion correction either. UPDATE (2 Dec 2026, evening): Batch C (section 6) relaxed PBE from the bonded geometries and ended at -0.19 to -0.20 eV with C-Au 2.09 A; Batch D (section 7) added D3 at these and other geometries.

## 2. Models against PBE

Rigid scan, 18 points (3 sites x 6 heights, 2.2 to 5.0 A), E_int error = model minus PBE:

| Model | mean error (eV) | RMSE (eV) | largest (eV) | force RMSE, all atoms (meV/A) | force RMSE, C atoms (meV/A) |
|---|---|---|---|---|---|
| MH-1 omat_pbe | +0.021 | 0.032 | 0.105 | 40 | 110 |
| MH-1 oc20 | +0.134 | 0.165 | 0.339 | 65 | 166 |
| MP-0 | -0.185 | 0.331 | 0.845 | 118 | 432 |
| MPA-0 | -0.630 | 0.753 | 1.322 | 109 | 414 |

Relaxed E_ads at each model's own minimum (eV): top / bridge / hcp.

| Model | own minimum | at the PBE geometry |
|---|---|---|
| MH-1 omat_pbe | -0.019 / -0.015 / -0.013 | -0.012 / -0.007 / -0.002 |
| MH-1 oc20 | +0.002 / +0.001 / +0.001 | +0.042 / +0.028 / +0.034 |
| MP-0 | -0.537 / -1.375 / -1.428 | -0.032 / -0.021 / -0.019 |
| MPA-0 | -0.916 / -1.476 / -1.476 | -0.517 / -0.428 / -0.440 |

Mean offset (model minus PBE) over the three sites at the model's own minimum: MP-0 -1.08 eV, MPA-0 -1.26 eV, MH-1 omat_pbe +0.02 eV, MH-1 oc20 +0.03 eV. At the PBE geometries: MP-0 +0.01, MPA-0 -0.43, MH-1 omat_pbe +0.03, MH-1 oc20 +0.07 eV.

Reading, with its status:
- MP-0 has the right energy at the PBE geometry (offset +0.008 eV) but a much deeper minimum of its own. In the scan its curve stays attractive at 2.2 and 2.6 A where PBE is repulsive (+0.5 to +0.7 eV at 2.2 A). The error is in the landscape at short distance, not in the far field. [CHECKED at all three sites in Batch B, section 5: PBE at the MP-0 geometries gives +0.50, -0.14 and -0.10 eV against MP-0's -0.54, -1.37 and -1.43 eV.]
- MPA-0 is attractive at every height and 0.43 to 0.52 eV too low even at the PBE geometry. [CHECKED at the 18 scan points and at the 3 PBE geometries]
- MH-1 omat_pbe follows PBE within about 0.1 eV over the scan and within 0.02 eV at the minima; MH-1 oc20 is too repulsive at short distance (+0.34 eV at most). [CHECKED, same conditions]
- Which model is best for an Au-acetylene study with chemisorbed or cationic species is NOT answered: nothing here probes chemisorption, undercoordinated sites, or charged Au.

## 3. Committee test (after Example_MLIP, M0)

Spearman correlation between the spread of the four models and the error of their mean: 0.85 over 840 atom force vectors from 21 PBE structures (median spread 85 meV/A, median error of the mean 41 meV/A); 0.99 over the 18 scan energies. Caveats: the 840 vectors are not independent (40 atoms per structure), the two MH-1 heads share a backbone, and the 0.99 is dominated by the short-height points where both spread and error are large. It shows the spread is large where the models are wrong in this set; it does not show it can pick out a wrong site.

## 4. What this changes in the plan

- The ordering metric (site ranking) has no testable pairs among the Batch A physisorbed minima, but that comparison is incomplete: the PBE energies at the model geometries (section 5) differ by site (bridge about -0.14, hcp -0.10, top +0.14 to +0.50 eV), so a site contrast may exist in the chemisorbed-like region. PBE relaxations from those geometries would test it. Undercoordinated sites (Au(211), Au38) and dispersion are further options. Each needs a separate decision. UPDATE: the PBE relaxations are done (section 6): the three bonded structures lie at -0.19 to -0.20 eV and differ by 0.011 eV (below the 0.05 eV threshold), so a site ordering is still not claimed; D3 single points are done (section 7).
- Batch B (section 5) has answered whether the models' deep minima are real in PBE: the depths are not (1.0 to 1.3 eV too deep), but the region is bound in PBE and PBE has not been relaxed there yet.
- Files: `results/05_batchA/` (CSV, JSON, figure `scan_pbe_vs_models.png`), local fetches `qe_outputs/batchA_fetch1` to `batchA_fetch3`, `batchA_fetch4_r26y`.

## 5. Batch B (r26b3, r26b4): PBE single points at the models' own relaxed geometries

Same PBE settings as Batch A, same references (PBE relaxed clean slab and gas). Error = E_ads(model at its own minimum) minus E_ads(PBE at that geometry). Rule fixed before the outputs existed: "spurious" if the error is below -0.25 eV; "minimum confirmed" if |error| <= 0.25 eV and the largest PBE force component <= 0.25 eV/A. Independent re-parse with ASE: 32 checks passed, 0 failed (`checks/check_batch_b.py`).

| Point | Au contacts, closest C-Au (A), C-C (A) | model E_ads (eV) | PBE E_ads at that geometry (eV) | error (eV) | largest PBE force component (eV/A) | verdict |
|---|---|---|---|---|---|---|
| MP-0 top | 1, 2.27, 1.268 | -0.537 | +0.496 | -1.034 | 1.58 | spurious |
| MP-0 bridge | 2, 2.11, 1.312 | -1.375 | -0.139 | -1.236 | 0.31 | spurious |
| MP-0 hcp | 3, 2.12, 1.364 | -1.428 | -0.096 | -1.332 | 0.62 | spurious |
| MPA-0 top | 1, 2.45, 1.231 | -0.916 | +0.142 | -1.059 | 0.38 | spurious |
| MPA-0 bridge | 2, 2.14, 1.311 | -1.476 | -0.150 | -1.327 | 0.31 | spurious |
| MPA-0 hcp (relaxed to a bridge-like site) | 2, 2.14, 1.311 | -1.476 | -0.148 | -1.328 | 0.32 | spurious |

Conditions: one slab, PBE without dispersion, single points at geometries relaxed by the models (not PBE minima), k 6x6x1, 50/400 Ry. The MP-0 top point repeats the earlier test cell (same total energy to 0.000 meV) and was known before the rule was written, so it is a reproduction; the other five are blind. Each point took 26 to 29 min on 16 cores.

What it shows, and what it does not:
- The models' binding energies at their own minima are 1.0 to 1.3 eV too deep, for both MP-0 and MPA-0 and at all three sites (verdict "spurious" by the rule above). [CHECKED]
- It does NOT show that PBE has no bond there. At the bridge-like and hcp geometries PBE gives -0.10 to -0.15 eV, lower than the physisorbed -0.03 eV the Batch A relaxations ended in, with residual forces of 0.3 to 0.6 eV/A, so a PBE minimum deeper than -0.15 eV probably lies close by. The Batch A relaxations found a local minimum, not the global one. [CHECKED for the energies; "probably lies close by" is a CONJECTURE until PBE is relaxed from these geometries]
- At top the model geometries are repulsive in PBE (+0.50 and +0.14 eV), so top contact is a poor site in PBE at these distances.
- The earlier line "PBE binds C2H2 on flat Au(111) by only 0.03 to 0.04 eV" must not be used for the surface. The accurate statement is: PBE relaxations from short repulsive starts end in a physisorbed minimum at -0.03 to -0.04 eV; PBE energies at the models' bonded geometries are -0.10 to -0.15 eV and not yet relaxed.
- Next test (needs a go): PBE relaxations from the MP-0 bridge, MP-0 hcp and MPA-0 bridge geometries (three distinct bonded starts; the top starts are repulsive and MPA-0 hcp duplicates MPA-0 bridge), clean slab and gas references already exist. DONE as r26b5 to r26b7; results in section 6.

## 6. Batch C (r26b5 to r26b7): PBE relaxed from the models' bonded geometries

Same PBE settings as Batch A (no dispersion), bottom 2 layers fixed, force threshold 1e-3 Ry/bohr (25.7 meV/A per component), references = PBE-relaxed clean slab and gas. Rule written before the outputs existed: "bonded in PBE" if the relaxation converged, the closest C-Au distance is below 2.8 A, and E_ads is at least 0.05 eV below the Batch A physisorbed minimum; "falls back" if converged with C-Au at 3.0 A or more. Independent ASE re-parse: 24 checks passed, 0 failed (`checks/check_batch_c.py`).

| Start (model, site) | BFGS energies | E_ads at start (eV) | E_ads PBE relaxed (eV) | model E_ads at its own minimum (eV) | closest C-Au (A) | Au contacts below 2.8 A | C-C (A) | largest free-atom force (meV/A) | reading |
|---|---|---|---|---|---|---|---|---|---|
| MP-0 bridge | 17 | -0.139 | -0.198 | -1.375 | 2.091 | 2 | 1.311 | 25.5 | bonded in PBE |
| MP-0 hcp | 27 | -0.096 | -0.187 | -1.428 | 2.095 | 3 | 1.347 | 24.6 | bonded in PBE |
| MPA-0 bridge | 14 | -0.150 | -0.198 | -1.476 | 2.092 | 2 | 1.312 | 24.6 | bonded in PBE |

What it shows:
- PBE keeps the molecule bonded. The three relaxations converged to E_ads = -0.19 to -0.20 eV with C-Au 2.09 A and C-C stretched to 1.31 to 1.35 A (gas 1.21 A), against the physisorbed minima of -0.028 (bridge) and -0.029 eV (hcp) from Batch A. The Batch A statement that PBE binds acetylene on flat Au(111) by only 0.03 eV is therefore a statement about the physisorbed local minimum only. [CHECKED for these three starts]
- The CONJECTURE in section 5 (a PBE minimum deeper than -0.15 eV lies close to the model geometries) is confirmed: the relaxations gained 0.05 to 0.09 eV over the single points at the model geometries. [CHECKED]
- The MP-0 and MPA-0 bridge starts end in one structure (largest coordinate difference of the four molecule atoms 0.006 A, same energy to 0.1 meV; `scripts/14_d3_at_relaxed_bonded.py`). The MP-0 hcp start ends in a different structure (three top-layer Au in contact, C2H2 midpoint 1.71 A above the top layer against 2.02 A for bridge; coordinate difference 1.2 A). The energy difference between the two structures is 0.011 eV, below the 0.05 eV threshold: no site ordering is claimed. [CHECKED for the numbers; what the structures are called is description only]
- The models at their own minima are still 1.18 to 1.28 eV deeper than PBE at the PBE bonded minimum. [CHECKED]

What it does not show: that the bonded state is the global PBE minimum for this slab (three starts, all from MACE geometries); whether MH-1 has a bonded minimum (answered afterwards in section 8: it does); any barrier between the physisorbed and bonded states; anything about other coverages, thicker slabs, or undercoordinated sites.

## 7. Batch D (r26b8 to r26b10): PBE+D3(BJ) single points

QE 7.5, `vdw_corr='grimme-d3'`, `dftd3_version=4` (BJ damping), three-body off; D3 is added after the SCF, so each run also reproduces the earlier PBE energy. Eleven single points at existing geometries (nothing relaxed again): the two references (PBE-relaxed clean slab and gas), the three PBE-relaxed physisorbed geometries (Batch A) and the six model-relaxed bonded geometries (Batch B). Independent ASE re-parse: 51 checks passed, 0 failed (`checks/check_batch_d.py`).

Gates written before any output existed, both passed:
- the PBE part of each new run (total energy minus QE's printed D3 term) equals the earlier PBE energy at the same geometry: largest deviation 0.012 meV (limit 1 meV);
- the D3 contribution to each E_ads from QE equals the one from torch-dftd (BJ, PBE, no three-body): 0.0 meV in all nine (limit 10 meV); absolute D3 energies agree to 0.02 meV. Both codes implement the same Grimme D3 model, so this checks settings and implementation, not whether D3 is right for this system.

| Geometry | E_ads PBE (eV) | D3 contribution (eV) | E_ads PBE+D3 (eV) | model own minimum (eV) | model minus PBE+D3 (eV) |
|---|---|---|---|---|---|
| PBE-relaxed physisorbed, top | -0.039 | -0.228 | -0.266 | | |
| PBE-relaxed physisorbed, bridge | -0.028 | -0.187 | -0.215 | | |
| PBE-relaxed physisorbed, hcp | -0.029 | -0.194 | -0.224 | | |
| MP-0 geometry, top | +0.496 | -0.307 | +0.189 | -0.537 | -0.726 |
| MP-0 geometry, bridge | -0.139 | -0.326 | -0.465 | -1.375 | -0.910 |
| MP-0 geometry, hcp | -0.096 | -0.331 | -0.426 | -1.428 | -1.001 |
| MPA-0 geometry, top | +0.142 | -0.377 | -0.234 | -0.916 | -0.682 |
| MPA-0 geometry, bridge | -0.150 | -0.411 | -0.561 | -1.476 | -0.915 |
| MPA-0 geometry, hcp | -0.148 | -0.415 | -0.563 | -1.476 | -0.913 |

Reading rule fixed before the outputs: at each site, diff = E_ads(PBE+D3, model-relaxed bonded geometry) minus E_ads(PBE+D3, PBE-relaxed physisorbed geometry); "bonded favoured" below -0.05 eV, "physisorbed favoured" above +0.05 eV, otherwise "not resolved".

| Point | diff (eV) | reading |
|---|---|---|
| MP-0 top | +0.455 | physisorbed favoured |
| MP-0 bridge | -0.249 | bonded favoured |
| MP-0 hcp | -0.203 | bonded favoured |
| MPA-0 top | +0.032 | not resolved |
| MPA-0 bridge | -0.346 | bonded favoured |
| MPA-0 hcp | -0.340 | bonded favoured |

What it shows, and what it does not:
- D3 is a large term here: -0.19 to -0.23 eV at the physisorbed geometries and -0.31 to -0.42 eV at the model geometries (gas phase C2H2 alone: -0.036 eV). [CHECKED]
- At bridge and hcp the bonded geometries are lower in PBE+D3 than the physisorbed ones by 0.20 to 0.35 eV; at top they are not (MP-0 top is repulsive in PBE). This is a statement about energies at these geometries; none was relaxed with D3, and the physisorbed geometry would also move closer to the surface under D3, so the true D3 difference is not given by this table. [CHECKED for the energies; the size of the true difference is a CONJECTURE]
- The overbinding of MP-0 and MPA-0 does not disappear when D3 is added to the reference: model minus PBE+D3 is -0.68 to -1.00 eV at the model geometries. MP-0 and MPA-0 were trained on PBE-type data without dispersion, so the PBE column (section 2 and 5) remains the primary comparison; the PBE+D3 column is context for readers who ask about dispersion. [CHECKED for the numbers]
- Estimate, not a QE result: adding torch-dftd D3 to the three PBE-relaxed bonded structures of section 6 gives D3 contributions of -0.434 to -0.443 eV and E_ads(PBE+D3) of -0.630 (MP-0 hcp), -0.632 (MPA-0 bridge) and -0.635 eV (MP-0 bridge). Valid because QE's D3 depends on geometry only and torch-dftd matched QE to 0.02 meV on the eleven geometries above, but no QE+D3 run exists at these three geometries, so it must be confirmed by a QE single point before it is quoted (`scripts/14_d3_at_relaxed_bonded.py`, `results/08_batchD/d3_at_relaxed_bonded.csv`). [UNVERIFIED by QE]
- Not done: D3-relaxed geometries, D3 for MH-1, any claim about which functional is closer to experiment (no experimental number was looked up).

## 8. The four models at, and relaxed from, the PBE bonded structures (laptop, no DFT)

`scripts/15_models_at_pbe_bonded.py`, rules written in its header before any output; independent re-evaluation `checks/check_models_bonded.py`: 33 checks passed, 0 failed. The PBE structures are those of section 6 (bridge from r26b5, hcp from r26b6; r26b7 equals the bridge one). Part A is the model evaluated at the PBE geometry with the clean slab and gas at their PBE geometries; part B relaxes each model from the PBE geometry (bottom 18 Au fixed, fmax 0.02 eV/A) and takes E_ads with the model's own relaxed references.

| Model | A: error at the PBE geometry, bridge / hcp (eV) | A: reading | B: own minimum E_ads, bridge / hcp (eV) | B: C-Au (A) | B: reading |
|---|---|---|---|---|---|
| MP-0 | -1.16 / -1.20 | overbinds | -1.375 / -1.429 | 2.10 / 2.12 | keeps a bonded minimum |
| MPA-0 | -1.23 / -1.28 | overbinds | -1.478 / -1.535 | 2.14 / 2.12 | keeps a bonded minimum |
| MH-1 omat_pbe | +0.108 / +0.030 | intermediate (0.108 is above the 0.10 limit) / agrees | -0.099 / -0.165 | 2.09 / 2.09 | keeps a bonded minimum |
| MH-1 oc20 | +0.36 / +0.35 | underbinds | +0.167 / +0.100 | 2.10 / 2.11 | intermediate (bonded local minimum above its physisorbed state) |

PBE for comparison: -0.198 (bridge) and -0.187 eV (hcp). Force RMSE of the model against the PBE forces at the PBE geometry: MH-1 omat_pbe 27 to 31 meV/A, MH-1 oc20 72 to 78, MP-0 67 to 83, MPA-0 77 to 87.

What it shows:
- MH-1 omat_pbe has a bonded minimum within 0.1 eV of PBE's, at nearly the PBE geometry (largest molecule displacement 0.05 A), and its physisorbed minimum is also close to PBE's (-0.015 against -0.028 eV). The earlier Tier 1 statement that both MH-1 heads "barely bind" acetylene described only the physisorbed local minimum its relaxations reached from the builder start; the outcome depends on the start geometry. [CHECKED]
- MP-0 and MPA-0 have bonded minima 1.2 to 1.5 eV deeper than PBE's, with the structure right (C-Au, C-C within about 0.05 A) and the energy wrong. [CHECKED]
- MH-1 oc20 has a bonded local minimum but it is unbound (+0.10 to +0.17 eV) and lies above its own physisorbed state. [CHECKED]
- Reproduction: MP-0 and MPA-0 bridge reach their Tier 1 minima within 0.001 eV. MPA-0 hcp relaxes to a deeper minimum (-1.535 eV) than the bridge-like one Tier 1 reported for MPA-0 hcp (-1.476 eV).

What it does not show: that MH-1 omat_pbe is accurate elsewhere (one slab, two bonded structures, no dispersion, no other site types); the landscape between the physisorbed and bonded states; any chemistry beyond acetylene on Au(111) at 1/9 monolayer.

MH-1 omat_pbe nudged elastic band between the physisorbed and bonded bridge structures (`scripts/21_neb_mh1.py`, model prediction only, no PBE yet): barrier +0.198 eV from the physisorbed end at C-Au about 2.5 A, bonded end 0.083 eV below the physisorbed end. MP-0 and MPA-0 have no barrier (MP-0 a bump of 0.04 eV near 3.7 to 3.5 A); MH-1 oc20 has a barrier of 0.43 eV and an unbound bonded end. PBE+D3 single points at seven of the nine images are staged (Batch F), with rules written before the outputs exist, to test these shapes.

## 9. Batch F (r26b19, r26b20): PBE and PBE+D3 along the MH-1 path from physisorbed to bonded (Au(111), bridge)

Seven PBE+D3 single points at the interior images of the MH-1 omat_pbe NEB of section 8 (images 1 to 7); image 0 is the PBE-relaxed physisorbed structure (Batch A, D3 from Batch D), image 8 the PBE-relaxed bonded structure (Batch C; its D3 term from torch-dftd, an estimate for this image only, confirmed by the Batch E first SCF to 0.03 meV, see the run log). E_ads against the PBE-relaxed clean slab and gas, k 6x6x1, 50/400 Ry, one slab. Gate fixed beforehand, passed: QE's D3 equals torch-dftd for all seven images (largest 0.023 meV, limit 1 meV). Independent re-parse `checks/check_batch_f.py`: 37 checks passed, 0 failed. Rules were written in `scripts/23_compare_batch_f.py` before any output existed.

| Image | C-Au (A) | PBE (eV) | PBE+D3 (eV) | MH-1 omat_pbe | MP-0 | MPA-0 | MH-1 oc20 |
|---|---|---|---|---|---|---|---|
| 0 (physisorbed) | 3.86 | -0.028 | -0.215 | -0.007 | -0.021 | -0.428 | +0.028 |
| 1 | 3.73 | -0.013 | -0.291 | -0.014 | +0.024 | -0.461 | +0.103 |
| 2 | 3.54 | -0.008 | -0.317 | -0.005 | +0.012 | -0.533 | +0.128 |
| 3 | 3.35 | +0.008 | -0.338 | +0.007 | -0.014 | -0.597 | +0.162 |
| 4 | 3.13 | +0.045 | -0.346 | +0.033 | -0.070 | -0.676 | +0.218 |
| 5 | 2.83 | +0.143 | -0.305 | +0.097 | -0.226 | -0.827 | +0.332 |
| 6 | 2.50 | +0.229 | -0.221 | +0.191 | -0.638 | -1.089 | +0.431 |
| 7 | 2.15 | -0.134 | -0.577 | -0.043 | -1.300 | -1.443 | +0.213 |
| 8 (bonded) | 2.09 | -0.198 | -0.635 | -0.090 | -1.356 | -1.428 | +0.165 |

Pre-set readings (PBE without D3 is the primary comparison; barrier = largest rise above image 0 along the path):
- PBE has a barrier of +0.257 eV along this path (maximum at image 6, C-Au 2.50 A). Two limits: a PBE minimum-energy path could have a lower barrier, so this is an upper bound for the PBE barrier only in that sense; and the sampled maximum can underestimate the maximum along the continuous MH-1 path, since the images are 0.3 to 0.4 A apart near the top.
- MH-1 omat_pbe (barrier +0.198 eV): "agrees on the barrier" (difference 0.059 eV, limit 0.10) and "profile agrees" (largest profile error 0.086 eV, limit 0.10).
- MP-0 (+0.045 eV) and MPA-0 (0.000 eV): "misses the barrier" and "overbinds along the path" (largest profile error -1.17 and -0.92 eV).
- MH-1 oc20 (+0.403 eV): "differs" (difference 0.146 eV) and "underbinds along the path" (largest profile error +0.306 eV).

PBE+D3 is not described well by the pre-set barrier definition, which measures from image 0: the PBE+D3 energy first falls by 0.13 eV (physisorbed region, -0.215 at image 0 to -0.346 at image 4) and image 6 lies 0.006 eV below image 0, so the written rule returns "no barrier (0.000 eV)". That is a property of where the path starts, not a statement that PBE+D3 is barrierless. A post-hoc readout, not covered by the rule: from the lowest physisorbed image (image 4) to image 6 the PBE+D3 energy rises by 0.125 eV, and the bonded end lies 0.289 eV below image 4. These are energies at geometries not relaxed with D3, so the true D3 barrier is not given by this table. [post-hoc, geometry-limited]

What it shows: MH-1 omat_pbe reproduces the PBE landscape between the two minima within 0.09 eV at every sampled image, including the barrier; MP-0 and MPA-0 have no barrier and are 0.9 to 1.2 eV too low at the bonded end of the path; MH-1 oc20 is too repulsive along the whole path. [CHECKED for the nine images]

What it does not show: a PBE minimum-energy path (no PBE NEB was run), how the barrier changes with D3-relaxed end structures, other sites or coverages.

## 10. Batch E (r26b11 to r26b14): PBE+D3(BJ) relaxations on Au(111)

Finished 3 Dec 2026; four jobs (references b11, bonded bridge b12, bonded hcp b13, physisorbed top b14), 31 of 31 files, equal sizes, `scripts/17_compare_batch_e.py` exit 0, independent re-parse `checks/check_batch_e.py` 36 passed, 0 failed (5 of 6 calculations; the physisorbed bridge b15 was never run). Outputs in `results/10_batchE/`. Setup: 3x3 Au(111) four-layer slab, one C2H2 (1/9 ML), PBE, QE 7.5, 50/400 Ry, k 6x6x1, D3(BJ) without three-body, bottom 18 Au fixed, references (clean slab 10 BFGS steps, gas one energy) relaxed with D3. Rules and gates were written in `scripts/17_compare_batch_e.py` on 2 Dec before any output existed.

Gates, both passed: G1 (first energy equals Batch D to 0.0001 meV for gas, clean slab and physisorbed top; the E_ads at the PBE-relaxed bonded starts equals the torch-dftd estimate to 0.03 and 0.01 meV) and G2 (all converged; largest free-atom force 21.9, 24.4 and 22.5 meV/A against the 25.7 meV/A limit, close to it but under).

| Final geometry | E_ads PBE+D3 (eV) | gain from relaxation (eV) | closest C-Au (A) | C-C (A) | type by the written rule |
|---|---|---|---|---|---|
| bonded bridge (from the PBE bonded structure) | -0.676 | -0.130 | 2.087 | 1.313 | bonded |
| bonded hcp (from the PBE bonded structure) | -0.662 | -0.120 | 2.097 | 1.335 | bonded |
| top, started at 3.5 A (Batch A physisorbed) | -0.363 | -0.186 | 2.885 | 1.213 | intermediate (2.8 to 3.0 A) |

"Gain" is measured against the same structure at its start geometry with the D3-relaxed references. With every geometry at its PBE minimum the bonded E_ads were -0.635 (bridge) and -0.630 eV (hcp), so full D3 relaxation changes them by -0.04 and -0.03 eV.

Pre-set readings:
- Site contrast, bonded: bridge minus hcp = -0.014 eV, below the 0.05 eV margin, NOT claimed.
- Bonded against physisorbed: NOT RETURNED by the rule. The only physisorbed-start relaxation ended at 2.885 A, which falls in the gap between "bonded" (< 2.8 A) and "physisorbed" (>= 3.0 A), so the written comparison has no physisorbed final. It did not become bonded (C-C 1.213 A, gas 1.208 A). I did not move the 3.0 A boundary after seeing 2.885 A.
- Physisorbed site contrast (top against bridge): not available, b15 was not run.

Post-hoc, outside the written rules, stated with its limit (one physisorbed start, top site only): the PBE+D3 minimum reached from the 3.5 A start lies at -0.363 eV, so the bonded bridge and hcp structures are 0.313 and 0.299 eV lower than it. The D3 relaxation of the physisorbed start moved the molecule from 3.5 A to 2.885 A, consistent with Batch F (PBE+D3 lowest at image 4, 3.13 A, -0.346 eV, at geometries not relaxed with D3). A barrier between this D3 minimum and the bonded state is not computed (the Batch F table is a path at PBE-type geometries). [post-hoc, one start]

Models with torch-dftd D3 added, evaluated at the PBE+D3 geometries above (not relaxed with the models), error = model+D3 minus PBE+D3 (eV); wording "agrees" |error| <= 0.10, "overbinds" <= -0.25, "underbinds" >= +0.25, otherwise "intermediate":

| Model | bonded bridge | bonded hcp | physisorbed top (2.885 A) |
|---|---|---|---|
| MP-0 | -1.142 overbinds | -1.158 overbinds | -0.076 agrees |
| MPA-0 | -1.207 overbinds | -1.215 overbinds | -0.739 overbinds |
| MH-1 omat_pbe | +0.125 intermediate | +0.098 agrees | +0.033 agrees |
| MH-1 oc20 | +0.404 underbinds | +0.403 underbinds | +0.170 intermediate |

The MH-1 omat_pbe bridge and hcp words differ only because 0.098 sits 0.002 eV under the 0.10 line; the plain statement is that it underbinds the bonded structures by 0.10 to 0.13 eV and agrees to 0.03 eV on the physisorbed one. Post-hoc derived quantity (bonded minus physisorbed top, model+D3; PBE+D3 gives -0.313 and -0.299): MH-1 omat_pbe -0.221 and -0.234, MP-0 -1.379 and -1.382, MPA-0 -0.781 and -0.774, MH-1 oc20 -0.079 and -0.066 eV. All four models put the bonded structure below the physisorbed one, as PBE+D3 does; the sizes of the gap are 0.07 to 0.09 eV too small for MH-1 omat_pbe, 1.07 to 1.08 eV too large for MP-0, 0.47 to 0.48 eV too large for MPA-0 and about 0.23 eV too small for MH-1 oc20. [post-hoc, from the CSV]

What it shows: with D3 and every geometry relaxed, the bonded acetylene on Au(111) is about 0.3 eV below the nearest physisorbed minimum found, and the bonded energy is -0.66 to -0.68 eV at both sites; MH-1 omat_pbe is the only model within about 0.13 eV of PBE+D3 at all three structures; MP-0 and MPA-0 overbind the bonded state by 1.1 to 1.2 eV. [CHECKED: 36 independent re-parse checks]

What it does not show: that the physisorbed state is a minimum of PBE+D3 at other sites (only top was relaxed), the bonded-against-physisorbed verdict of the written rule (it returned none), a D3 barrier, the models' own D3-relaxed minima (the models were evaluated at the PBE+D3 geometries), larger cells or other coverage, whether D3 on top of these models is the right way to compare them (a common practice, not a property of the models).

## 11. Batch G (r26b16 to r26b18): PBE bulk Au, clean Au(211), eight single points at MH-1 Au(211) structures. STATE: PARTIAL, no Au(211) E_ads [state of 3 Dec; SUPERSEDED by section 12, where b22 converged the clean slab]

All three jobs finished on 3 Dec 2026 (60 of 60 files, equal sizes). `scripts/20_compare_batch_g.py` exit 0; `checks/check_batch_g.py` 16 calculations, 42 checks passed, 2 failed. The two failures are not bookkeeping errors: they are the asserts that the clean Au(211) relaxation converged and that its largest free-atom force is within 25.7 meV/A, and both are false (see below), which is also what the compare script reports. Rules and gates were written in `scripts/20_compare_batch_g.py` on 2 Dec before any output existed.

1. Bulk fcc Au, PBE (50/400 Ry, MV 0.01 Ry, k 14x14x14, seven lattice constants 4.10 to 4.22 A): quadratic through the five points nearest the minimum gives a0 = 4.1642 A. The slabs use 4.16 A, difference 0.004 A against the 0.02 A limit: "assumption supported". [CHECKED]
2. Clean Au(211) PBE relaxation (r26b16, 36 atoms, 18 bottom Au fixed, k 7x6x1, 22 k points): NOT CONVERGED. It stopped by itself at `max_seconds = 41000` (40899 s of cpu time, "Maximum CPU time exceeded", exit 0) after 14 BFGS energies: total force 0.00547 Ry/bohr, largest free-atom force component 44.7 meV/A against the 25.7 meV/A limit. Energy against the last step, meV: step 10 +10.1, 11 +6.7, 12 +3.7, 13 +1.8, 14 0, so the last four steps lowered it by 3.5, 3.0, 1.9 and 1.8 meV. The energy left to gain is not measured. If the decrements shrank by a factor 0.5, 0.8 or 0.9 per step, the remainder would be about 2, 7 or 16 meV (arithmetic from the last decrement, not a result). The gate fixed beforehand requires convergence, so the formal result is: no Au(211) clean reference, hence NO E_ads (PBE or PBE+D3) for any of the eight single points and no model-minus-PBE error table for Au(211).
3. The eight single points s211_1 to s211_8 (PBE+D3 in QE, geometries are MH-1 omat_pbe minima from `scripts/18_au211_mh1_starts.py`) all finished with one converged SCF. The D3 gate (QE against torch-dftd within 1 meV) was not evaluated because the script stops at the failed clean-slab gate.

What can be said without the clean slab (differences of total energies between the eight; they share one clean slab and one gas molecule, so the reference cancels). This is OUTSIDE the script's written flow: the ordering rule text is the one in the script header (pairs with a PBE difference above 0.05 eV, 24 of 28; wrong if the model's difference has the opposite sign), but the script never reached it, so treat the numbers as interim; they come from my scratch script `interim_au211_order.py` on files that are byte-identical (md5, 8 of 8) to the verified fetch. PBE energy relative to the lowest of the eight, eV: s211_1 (terrace top, perpendicular, MP-0 start) 0.000, s211_2 (terrace top, para, MP-0 start) +0.104, s211_5 (edge-terrace bridge, para, builder start) +0.361, s211_4 (edge top, across edge) +0.372, s211_3 (edge top, along edge) +0.407, s211_7 (terrace top, physisorbed) +0.528, s211_8 (edge bridge along edge, 2.9 A) +0.529, s211_6 (edge bridge across edge, MP-0 start) +0.582. Pairs ordered wrongly (rms error of the energy differences over the 24 pairs): MH-1 omat_pbe 0 (0.036 eV), MH-1 oc20 1 (0.111 eV), MP-0 5 (0.79 eV), MPA-0 5 (0.52 eV); the wrong pairs of MP-0 and MPA-0 all involve s211_6. Limits: the eight geometries are MH-1 minima, so the PBE energies are at MH-1 geometries (not PBE minima), which favours MH-1; one slab, one adsorbate, k 7x6x1 untested for convergence. [interim]

What it shows: the lattice constant assumption holds for PBE; Au(211) PBE numbers are not available yet because the clean slab needs about as many more steps again [CORRECTED on 3 Dec after b22: this was wrong, three more BFGS steps were enough, see section 12]; among the eight MH-1 structures MH-1 omat_pbe orders the PBE energies correctly and the older models do not (interim; made formal in section 12). What it does not show: any Au(211) adsorption energy, any model error on Au(211), a PBE minimum on Au(211), k-point convergence. Next step staged but not run: continuation of the clean-slab relaxation as b22 (`scripts/25_stage_batch_i.py`, rule in its header) [it was run and finished, section 12].

## 12. Batch G completed with the continuation b22 (r26b22): clean Au(211) converged, Au(211) E_ads at the eight MH-1 structures

Rule written beforehand (header of `scripts/25_stage_batch_i.py`, 3 Dec before any b22 output): the clean reference is b22 if "bfgs converged" and the largest free-atom force component is at most 25.7 meV/A; otherwise the Au(211) E_ads stay provisional. `scripts/20_compare_batch_g.py` and `checks/check_batch_g.py` were rerun with the optional `CLEAN_PW` setting (b22's pw.out in place of b16's; no gate, rule or reading changed) into `results/12_batchG_b22/` (the b16-state record in `results/12_batchG/` is kept). Compare exit 0; check 16 of 16 calculations, 60 checks passed, 0 failed.

1. b22 (16 cores): started from the last geometry b16 proposed (largest 0.008 A from b16's 14th geometry; the staged geometry is reproduced to 3.5e-7 A). 4 BFGS energies (3 steps), "bfgs converged", total force 0.004176 to 0.002804 Ry/bohr, **largest free-atom force component 25.1 meV/A against the 25.7 limit: gate passed, by 0.6 meV/A, a small margin**. Cpu 4407 s, about 18 min per energy against about 50 min in b16 (a different machine; I did not examine why). Final energy -27904.50757188 Ry. [CHECKED: ASE re-parse, 60 of 60]
2. Energy bookkeeping, meV: b22's first energy is 1.28 below b16's 14th (the BFGS step b16 had proposed), then the three steps lowered it by 0.22, 0.22 and 0.28; in total b22 ends 2.00 meV below b16's last energy. This equals the lowest of the three extrapolations in section 11 (2, 7, 16 meV); the other two were too pessimistic. The decrements do not shrink (0.22, 0.22, 0.28), so the energy is not shown to be at its minimum: a few meV more relaxation is possible (extrapolation, not measured). What that would change: a common shift of the clean energy moves all eight E_ads(PBE) by the same amount and leaves the ordering counts and the readings unchanged except for values sitting within a few meV of a reading line: MP-0 at s211_8 (error -0.248 eV, "intermediate", 2 meV from the -0.25 "overbinds" line); MH-1 oc20 at s211_2 (+0.240) and s211_6 (+0.263) are 10 and 13 meV from the +0.25 line.
3. Gate G-D3 (QE's D3 of each single point against torch-dftd, BJ, PBE, no three-body, at the same geometry): passed, largest difference 0.016 meV against the 1 meV limit (this checks that the two codes use the same settings, not that D3 is right). Bulk a0 = 4.1642 A, assumption supported (unchanged).
4. The eight Au(211) single points (PBE+D3 in QE at the MH-1 omat_pbe structures; D3 not relaxed; clean slab = b22, gas = Batch A). Labels are the starting guesses (`scripts/18_au211_mh1_starts.py`), not the final sites:

| calc | label (start) | closest C-Au (A) | MH-1 type | E_ads PBE (eV) | D3 part (eV) | E_ads PBE+D3 (eV) | MH-1 own E_ads (eV) | MH-1 minus PBE (eV) | reading |
|---|---|---|---|---|---|---|---|---|---|
| s211_1 | terrace top, perpendicular (MP-0 start) | 2.074 | bonded | -0.552 | -0.389 | -0.942 | -0.520 | +0.032 | agrees |
| s211_2 | terrace top, para (MP-0 start) | 2.066 | bonded | -0.448 | -0.375 | -0.823 | -0.474 | -0.026 | agrees |
| s211_3 | edge top, along edge (builder) | 2.399 | bonded | -0.145 | -0.348 | -0.494 | -0.104 | +0.041 | agrees |
| s211_4 | edge top, across edge (builder) | 2.369 | bonded | -0.180 | -0.358 | -0.538 | -0.152 | +0.028 | agrees |
| s211_5 | edge-terrace bridge, para (builder) | 2.360 | bonded | -0.191 | -0.360 | -0.551 | -0.166 | +0.025 | agrees |
| s211_6 | edge bridge, across edge (MP-0 start) | 2.265 | bonded | +0.030 | -0.403 | -0.373 | +0.057 | +0.027 | agrees |
| s211_7 | terrace top, para (builder) | 4.133 | physisorbed | -0.024 | -0.214 | -0.238 | -0.025 | -0.000 | agrees |
| s211_8 | edge bridge, along edge (builder) | 2.915 | intermediate | -0.023 | -0.324 | -0.347 | -0.034 | -0.010 | agrees |

The PBE order, most to least bound: s211_1, s211_2, s211_5, s211_4, s211_3, then s211_7 and s211_8 (-0.024, -0.023, within 1 meV), then s211_6 (+0.030, the only point PBE does not bind). With D3 the order changes at the weak end: s211_6 (-0.373) and s211_8 (-0.347) sit below s211_7 (-0.238), because the D3 part is 0.21 to 0.40 eV and varies between structures.
5. The four models at the same eight geometries (model energies of slab + C2H2, of the PBE-relaxed clean Au(211) and of the PBE gas; error = model minus PBE; reading words as in the script header). Mean error is the signed mean over the eight; range in brackets: MP-0 -0.612 eV (-1.263 to +0.018; 6 overbinds, 1 intermediate, 1 agrees), MPA-0 -0.983 (-1.359 to -0.343; 8 overbinds), MH-1 omat_pbe +0.007 (-0.033 to +0.034; 8 agrees), MH-1 oc20 +0.213 (+0.068 to +0.308; 2 underbinds, 5 intermediate, 1 agrees). Ordering among the eight (24 of the 28 pairs have a PBE difference above 0.05 eV; wrong if the model's difference has the opposite sign): MH-1 omat_pbe 0 wrong, MH-1 oc20 1, MP-0 5, MPA-0 5; the same counts as the interim numbers of section 11. [CHECKED: ASE energies and torch-dftd recomputation of every E_ads, within 2 meV]

What it shows, in this setup: with a converged clean slab, MH-1 omat_pbe agrees with PBE to within 0.041 eV at all eight of its own Au(211) structures (bonded, physisorbed and one intermediate) and orders them as PBE does; MH-1 oc20 underbinds by 0.07 to 0.31 eV and misorders one pair; MP-0 and MPA-0 overbind at the bonded structures by 0.3 to 1.4 eV, as on Au(111). PBE binds the physisorbed-type points s211_7 and s211_8 by only 0.02 eV; D3 adds 0.21 to 0.40 eV to every point.

What it does not show, and the limits: (a) the eight PBE energies are single points at MH-1 geometries, not PBE minima. On Au(111) the PBE relaxation from model geometries lowered E_ads by 0.05 to 0.09 eV (section 6); if Au(211) behaves alike, the PBE-relaxed values are lower than the table's and MH-1's errors could rise from at most 0.041 to roughly 0.1 eV, which is the "agrees" line (by analogy, not measured) [UPDATE 4 Dec, section 13: for the four structures relaxed in PBE the relaxation lowered E_ads by only 0.009 to 0.024 eV and MH-1's own-minimum error stayed at or under 0.051 eV; the analogy did not hold for those four]. The agreement of MH-1 omat_pbe is therefore agreement of its energies at its own structures, which favours MH-1. (b) One clean slab at a force threshold of 25.7 meV/A (point 2), one adsorbate, one cell, k 7x6x1 (22 k points) not tested for convergence, no thicker slab, no other coverage. (c) Post-hoc, not a pre-set test: s211_1 (-0.552 eV PBE) is 0.35 eV more bound than the PBE-relaxed Au(111) bonded bridge (-0.198 eV, section 6); the start labels differ (perpendicular against flat bridge) and I have not examined the final geometry, so no facet effect is claimed. (d) No D3-relaxed Au(211) geometry and no model-relaxed PBE+D3 comparison. (e) The comparison with Au(111) numbers uses a different slab, a different k mesh and PBE-relaxed instead of single-point geometries.

## 13. Batch J (r26b23 to r26b26): PBE relaxations of four Au(211) structures. STATE: COMPLETE, all four converged (three of the four were first analysed as an interim result; this is the final section)

Rules and gates were written in the header of `scripts/26_stage_batch_j.py` on 3 Dec before any output existed; `scripts/27_compare_batch_j.py` implements them without change. The four structures were chosen after seeing the Batch G single points (stated in that header). The raw outputs are in `qe_outputs/r26y_fetch9` (7 of 7 files per job, sizes equal); `scripts/27_compare_batch_j.py` and `checks/check_batch_j.py` ran on all four (both exit 0) and wrote `results/13_batchJ/`. An earlier run on the first three (38 checks passed) gave numbers for those three that are unchanged in the final run. The check re-parses with ASE, recomputes the PBE part of each single point with torch-dftd and the closest C-Au distance with an explicit loop over periodic images: 50 checks passed, 0 failed (4 of 4 calculations). The check does not re-evaluate the model energies of R2 and R4 (the four MACE models); those come from the compare script alone, the same code path as Batch G.

1. Gates. G1 (first energy equals the PBE part of the single point within 1 meV): 0.0000 meV for all four (the independent route through ASE and torch-dftd gives -0.016 meV, the known 0.014 meV difference between QE's printed D3 term and torch-dftd). G2: "bfgs converged", JOB DONE, exit 0, largest free-atom force component 25.563 (s211_1, on a free Au atom), 22.584 (s211_2), 21.345 (s211_5) and 21.423 meV/A (s211_6) against the 25.7 limit, the 18 fixed Au moved by at most 3.2e-7 A. All four pass, so all four count in R1 to R5. **s211_1 passes narrowly, by 0.14 meV/A against the written 25.7 (QE's own threshold is 25.711).** Had it been counted as PROVISIONAL, it would be left out of R1 to R4 and the result would be the three-structure interim one: no conclusion below depends on it alone. Cost: 17 (b23), 13 (b24), 18 (b25) and 15 (b26) BFGS energies, wall 12.4 h (44528 s), 4.7, 5.6 and 5.0 h; b23 took about 2.4 times longer than the others for 17 energies (machine not examined).
2. E_ads (PBE, eV; clean = r26b22, gas = Batch A; same references for both columns):

| calc | start label | single point | relaxed | gain | closest C-Au before to after (A) | adsorbate rms (A) | R3 | PBE+D3, D3 not relaxed |
|---|---|---|---|---|---|---|---|---|
| s211_1 | terrace top, perpendicular (MP-0 start) | -0.5523 | -0.5700 | -0.0177 | 2.074 to 2.072 | 0.068 | the same minimum | -0.906 (D3 part -0.336) |
| s211_2 | terrace top, para (MP-0 start) | -0.4481 | -0.4578 | -0.0097 | 2.066 to 2.071 | 0.041 | the same minimum | -0.815 (D3 part -0.357) |
| s211_5 | edge-terrace bridge, para (builder) | -0.1911 | -0.2001 | -0.0091 | 2.360 to 2.384 | 0.034 | the same minimum | -0.525 (-0.325) |
| s211_6 | edge bridge, across edge (MP-0 start) | +0.0300 | +0.0060 | -0.0240 | 2.265 to 2.315 | 0.075 | the same minimum | -0.388 (-0.394) |

3. The pre-set conjecture (written before any output: gain between -0.03 and -0.12 eV, by analogy with Au(111) where PBE relaxation gained 0.05 to 0.09 eV; "analogy does not hold" above -0.01 or below -0.15 eV): s211_2 and s211_5 read "analogy does not hold" (gains of 9.7 and 9.1 meV, 0.3 and 0.9 meV beyond the margin line), s211_1 (17.7 meV) and s211_6 (24.0 meV) read "outside the band, inside the margin". None of the four gains reaches the lower edge of the conjectured band (30 meV): the conjecture is NOT supported, for any of the four. A possible reason, inference only and not tested here: the starting geometries are minima of MH-1 omat_pbe, a model trained on PBE data, whereas the Au(111) relaxations started from other models' geometries (section 6; I did not recheck which). The gain is a difference of two energies against the same clean and gas references, so the clean slab's residual relaxation (section 12, point 2) cancels in it; the relaxation residuals (force 21 to 26 meV/A, energy criterion 1e-4 Ry = 1.4 meV) do not.
4. R3 structure retention: all four keep their structure (bonded to bonded, closest C-Au change 0.002, 0.005, 0.024 and 0.050 A against the 0.15 limit, adsorbate rms 0.034 to 0.075 A against 0.30): the relaxations stayed in the MH-1 minima's basins, they did not find other structures. This says nothing about structures reached from other starts.
5. R1, MH-1 omat_pbe at its own minimum against the PBE-relaxed E_ads (error = model minus PBE; reading words as before): s211_1 +0.050, s211_2 -0.016, s211_5 +0.034, s211_6 +0.051 eV, all "agrees". For the same structures against the PBE single points (section 12) the errors were +0.032, -0.026, +0.025 and +0.027 eV; they moved by +0.018, +0.010, +0.009 and +0.024 eV, the size of the gains, because the MH-1 values are the same. The written verdict for the four converged structures: "survives" (largest error 0.051 eV against the 0.10 line, a margin of about 0.05 eV).
6. R2, the four models at the PBE-relaxed geometries (clean slab = r26b22 geometry, gas = Batch A PBE geometry; error = model minus PBE, s211_1 / s211_2 / s211_5 / s211_6; mean): MP-0 -1.239 / -1.269 / -0.362 / -1.041 (-0.978), all "overbinds"; MPA-0 -1.282 / -1.353 / -0.979 / -1.137 (-1.188), all "overbinds"; MH-1 omat_pbe +0.059 / -0.016 / +0.034 / +0.076 (+0.038), all "agrees"; MH-1 oc20 +0.281 / +0.236 / +0.194 / +0.296 (+0.252), "underbinds", "intermediate", "intermediate", "underbinds" (0.281 and 0.296 are above the +0.25 line; the other two are 14 and 56 meV below it). MH-1 omat_pbe's E_ads at the PBE geometries (-0.511, -0.474, -0.166, +0.082 eV) is within 9.5, 0.2, 0.2 and 25 meV of its own-minimum values (-0.520, -0.474, -0.166, +0.057 eV); the two references differ (own-relaxed clean slab against the PBE-relaxed one), so this is not a pure geometry effect. [CHECKED for R1 and R5 only, see above]
7. R4 ordering (four structures, six pairs, all with a PBE difference above 0.05 eV; counts only, no rate): MP-0 1 wrong (s211_5 against s211_6), MPA-0 0, MH-1 omat_pbe 0, MH-1 oc20 0, MH-1 omat_pbe own-minimum column 0. PBE order: s211_1 < s211_2 < s211_5 < s211_6, the same as for the single points of section 12 and unchanged by D3 (not relaxed).
8. R5: PBE+D3 with D3 not relaxed (D3 part from torch-dftd, BJ, PBE, no three-body, at the PBE-relaxed geometries; the check recomputes it): -0.906, -0.815, -0.525 and -0.388 eV (s211_1, 2, 5, 6) against the single-point values of section 12 (-0.942, -0.823, -0.551, -0.373). The D3 part itself is less negative at the PBE geometries by 0.053, 0.018, 0.035 and 0.009 eV (from the two tables); a likely cause, not tested, is that the single points carry MH-1's slab geometry while the relaxed ones are PBE's. Not a PBE+D3 minimum.

What it shows, in this setup: at all four chosen Au(211) structures, PBE relaxation from the MH-1 omat_pbe minima lowers E_ads by only 0.009 to 0.024 eV and leaves the structure essentially unchanged (closest C-Au changes by at most 0.05 A); MH-1 omat_pbe stays within 0.051 eV of PBE (own minimum against PBE minimum; 0.076 eV at the PBE geometries) and orders the four as PBE does; MP-0 and MPA-0 still overbind (0.36 to 1.35 eV) and MH-1 oc20 still underbinds or sits between (0.19 to 0.30 eV). The worry of section 12 (a), that relaxing would push MH-1's error towards 0.1 eV, is not borne out for these four. The pre-set Au(111) analogy for the size of the relaxation gain does not hold: 0 of 4 gains in the conjectured band.

What it does not show, and the limits: (a) the four structures were chosen after the single points were known (the two most strongly bound, one at -0.19 eV and the one that PBE does not bind) and are not a random sample of Au(211) sites; the other four (s211_3, s211_4, s211_7, s211_8) are not relaxed, so the statement "MH-1 omat_pbe agrees at the PBE minima" covers four structures, not eight [UPDATE 7 Dec: the other four were relaxed in Batch K, section 14, and the statement now covers eight]; (b) one clean slab (force limit 25.7 meV/A, section 12 point 2), one adsorbate, one cell, k 7x6x1 not tested for convergence, no thicker slab; the final forces (21 to 26 meV/A) are at or just under the limit, s211_1 by only 0.14 meV/A, so a few meV of relaxation energy may remain (not measured); (c) relaxed in PBE without D3 only; the PBE+D3 column is D3 added at PBE geometries, not relaxed, and the D3-relaxed Au(111) shift was 0.03 to 0.04 eV (section 10), so it could be of that order here (by analogy, not measured); (d) four structures give six pairs for R4, a count with no statistics; (e) all four relaxations stayed in the basins of the MH-1 minima they started from, so this says nothing about PBE minima that MH-1 does not have; (f) the reason offered in point 3 for the small gains (start geometries already at MH-1 minima) is a guess; (g) the model errors of R2 and R4 are not covered by the independent check (R1, R5, G1, G2, R3 and E_ads are) [UPDATE 7 Dec: now covered, `checks/check_report.py` re-evaluates all four models at all eight PBE geometries and reproduces the tables to 0.2 meV, section 16].

## 14. Batch K (r26b27 to r26b30): PBE relaxations of the other four Au(211) structures. STATE: COMPLETE, all four converged

Written up on 7 Dec 2026; the raw outputs are in `qe_outputs/r26y_fetch10`. Rules and gates were written in the header of `scripts/28_stage_batch_k.py` on 4 Dec before any output existed: G1 and G2 and R1 to R5 as in Batch J, with the Batch J conjecture replaced by a prediction written after Batch J and before any Batch K output (|gain| <= 0.03 eV), and combined-eight rules C1 to C4 for `scripts/32_combine_au211_eight.py`. `scripts/31_compare_batch_k.py` implements them without change. Independent ASE re-parse `checks/check_batch_k.py`, rerun 7 Dec: 50 passed, 0 failed (4 of 4 calculations).

| calc | start label | BFGS energies | largest free-atom force (meV/A) | E_ads PBE single point, relaxed (eV) | gain (eV) | closest C-Au before to after (A) | adsorbate rms (A) | R3 | MH-1 own minus PBE (eV) | PBE+D3, D3 not relaxed (eV) |
|---|---|---|---|---|---|---|---|---|---|---|
| s211_3 (b27) | edge top, along edge (builder) | 20 | 22.3 | -0.1452, -0.1549 | -0.0098 | 2.399 to 2.425 | 0.058 | the same minimum | +0.0507 | -0.462 |
| s211_4 (b28) | edge top, across edge (builder) | 17 | 23.5 | -0.1801, -0.1891 | -0.0090 | 2.369 to 2.367 | 0.039 | the same minimum | +0.0371 | -0.510 |
| s211_7 (b29) | terrace top, para (builder, physisorbed) | 9 | 23.6 | -0.0242, -0.0287 | -0.0045 | 4.133 to 4.087 | 0.017 | the same minimum | +0.0042 | -0.224 |
| s211_8 (b30) | edge bridge, along edge (builder, 2.9 A) | 32 | 22.0 | -0.0234, -0.0518 | -0.0285 | 2.915 to 3.272 | 0.33 | DIFFERENT structure | +0.0180 | -0.287 |

1. Gates: G1 0.0000 meV for all four, G2 passed for all four (bfgs converged, fixed Au moved by at most 3.2e-7 A).
2. Prediction |gain| <= 0.03 eV: all four "as predicted"; s211_8 (28.5 meV) is 1.5 meV inside the limit. Gains over all eight Au(211) structures (Batches J and K): 4.5 to 28.5 meV, mean 14.0 meV. The Batch J conjecture (30 to 120 meV from the Au(111) analogy) is therefore not supported for any of the eight.
3. R3: s211_3, s211_4 and s211_7 stay in their MH-1 minima. **s211_8 does not**: during the 32 BFGS energies the molecule moved from closest C-Au 2.915 A (type "intermediate") to 3.272 A (type "physisorbed"), adsorbate rms 0.33 A against the 0.30 A limit, so its PBE-relaxed structure is a different structure from the MH-1 one. E_ads at the PBE minimum -0.052 eV, MH-1 at its own minimum -0.034 eV, difference +0.018 eV; the comparison is "MH-1 energy at its minimum against PBE energy at a nearby but different minimum".
4. R1 (MH-1 omat_pbe own minimum minus PBE-relaxed): +0.051, +0.037, +0.004, +0.018 eV, all "agrees"; verdict for these four "survives".
5. What it does not show: the same as Batch J (a)-(g) except that all eight structures are now relaxed; the structures are MH-1 minima and say nothing about PBE minima that MH-1 does not have; the D3 column is D3 added at PBE geometries, not relaxed.

## 15. k-point test (r26b31 to r26b36): Au(211), 7x6x1 against 10x8x1 and 13x11x1. STATE: COMPLETE, the pre-set rule was NOT met

Rules were written in the header of `scripts/29_stage_ktest.py` on 4 Dec before any output: K1 the 7x6x1 control reproduces the last relaxation energy within 0.5 meV; K2 "7x6x1 adequate" if |E_ads(13x11) - E_ads(7x6)| <= 0.010 eV and |E_ads(13x11) - E_ads(10x8)| <= 0.005 eV for both structures, otherwise "not adequate, 10x8 and 13x11 agree" or "not converged within 13x11"; K3 whether any MH-1 omat_pbe reading word changes. Structures: clean Au(211) (from r26b22), s211_2 (from r26b24), s211_6 (from r26b26), each a single SCF at the final relaxed geometry. Outputs `results/16_ktest/` (4 Dec 11:56); `checks/check_ktest.py`, rerun 7 Dec: 63 passed, 0 failed.

| | K1 control minus last relaxation energy (meV) | E_ads 7x6x1 | 10x8x1 | 13x11x1 (eV) | 10x8 minus 7x6 | 13x11 minus 7x6 | 13x11 minus 10x8 (eV) |
|---|---|---|---|---|---|---|---|
| s211_2 (terrace top) | 0.0038 | -0.4578 | -0.4792 | -0.4781 | -0.0214 | -0.0203 | +0.0012 |
| s211_6 (edge bridge) | 0.0039 | +0.0060 | -0.0063 | -0.0006 | -0.0123 | -0.0066 | +0.0057 |

(clean slab: control 0.0041 meV; total energy 10x8 minus 7x6 +18.57 meV, 13x11 minus 10x8 -1.88 meV; 22, 42 and 72 k points.)

- K1 passed. **K2: the rule is not met**, verdict "not converged within 13x11": s211_2 differs by 20.3 meV between 7x6 and 13x11 (limit 10), s211_6 by 5.7 meV between 10x8 and 13x11 (limit 5). The two E_ads move differently (s211_2 monotonic, s211_6 not), so there is no single correction.
- K3: no reading word changes. MH-1 omat_pbe's own-minimum error at 13x11 is +0.004 eV for s211_2 (-0.016 at 7x6) and +0.057 eV for s211_6 (+0.051 at 7x6); both stay "agrees" (limit 0.10).
- Consequence, stated as a limit and not as a result: all Au(211) E_ads of this folder carry an uncertainty of order 10 to 20 meV from the mesh (two structures tested), which is small against the 0.10 eV reading line and against the 0.05 eV ranking margin but is not zero; the 0.05 eV margin is about two to five times that. Whether 13x11 is itself converged is not shown (10x8 to 13x11 changes E_ads by 1.2 and 5.7 meV).

## 16. The eight Au(211) structures combined, and the independent recomputation behind the report

`scripts/32_combine_au211_eight.py` (rules C1 to C4 of `scripts/28_stage_batch_k.py`) into `results/17_au211_eight/`, then `checks/check_report.py` into `results/18_report_check/` (numbers as JSON and CSV, log `check_report.log`). Run 7 Dec 2026: **195 checks passed, 0 failed, 88 raw QE files parsed**. What makes it independent of the earlier chain: a regex parser for pw.out and pw.in instead of ASE; structures rebuilt by hand; constants from scipy CODATA (Ry to eV, bohr; 25.71 meV/A force limit); an explicit 27-image loop for the closest C-Au distance; one E_ads recomputed by hand (s211_2: -0.45778 eV); invariance of the model energies under atom reordering and a rigid shift; the four MACE models re-evaluated at all eight PBE geometries (32 values, equal to the tables to 0.2 meV; this closes the gap noted in section 13 (g)); the stored MH-1 minima re-evaluated (largest free-atom force 11.4 to 18.6 meV/A over the eight, so they are minima of the model at fmax 0.02 eV/A). Mistakes in my own check found on the first run (9 failures, none in the data): the MH-1 structures differ from the single-point inputs by a perfectly uniform -6.0 A shift in z (slab re-centring; now tested as a uniform shift with equal symbols), and the profile error of the Au(111) path is defined relative to image 0 as in `scripts/23_compare_batch_f.py`, not as an absolute E_ads. Those two definitions were fixed in the check, not in the data.

Combined result (PBE relaxed, model minus PBE at the PBE geometry; "own minimum" column in brackets for MH-1 omat_pbe):
- PBE E_ads (eV): s211_1 -0.570, s211_2 -0.458, s211_5 -0.200, s211_4 -0.189, s211_3 -0.155, s211_8 -0.052, s211_7 -0.029, s211_6 +0.006. Six bonded, two physisorbed (s211_7, s211_8). rms difference between the 28 pairs: 0.292 eV.
- MH-1 omat_pbe: -0.016 to +0.076 eV (mean +0.033), 8 of 8 "agrees" (own minimum: -0.016 to +0.051, mean +0.029); MH-1 oc20: +0.051 to +0.296 (mean +0.195), 1 agrees, 5 intermediate, 2 underbinds; MP-0: -1.269 to +0.001 (mean -0.586), 6 overbinds, 2 agrees (the two physisorbed ones); MPA-0: -1.353 to -0.361 (mean -0.944), 8 overbinds.
- Ordering, margin 0.05 eV (23 of 28 pairs tested): wrong pairs MH-1 omat_pbe 0, MH-1 oc20 2 (s211_3 with s211_7 and with s211_8), MP-0 4 (s211_6 with s211_3, s211_4, s211_5 and s211_8), MPA-0 2 (s211_6 with s211_3 and s211_8). At margin 0.02 (27 pairs): 0, 3, 5, 3; at 0.10 (22 pairs): 0, 2, 3, 1. Rms error of the pair differences over rms pair difference: MH-1 omat_pbe 0.149, MH-1 oc20 0.404, MP-0 2.515, MPA-0 1.723 (above 1 is the failure case set in advance (README.md, pre-set metrics)).
- Reference sensitivity (model-own relaxed clean slab and gas instead of the PBE-geometry ones): one common shift per model, MP-0 +0.056, MPA-0 +0.020, MH-1 omat_pbe +0.007, MH-1 oc20 +0.093 eV; pair errors and counts cannot change; reading words are unchanged except for MH-1 oc20.

**Stress test of the ranking ratio** (added to `checks/check_report.py` on 7 Dec, 9 checks; pair error is error_i minus error_j, so no new model call): the ratio computed from the error differences equals the one computed from the model and PBE pair differences to 1e-9. Leaving out any single structure: MP-0 2.38 to 3.09, MPA-0 1.38 to 2.27 (always above 1), MH-1 omat_pbe 0.13 to 0.20, MH-1 oc20 0.31 to 0.52 (always below 1). On the **six bonded structures alone**: MP-0 2.14 (2.60 without s211_6), **MPA-0 0.81 (1.02 without s211_6)**, MH-1 omat_pbe 0.15, MH-1 oc20 0.21. So the claim "MP-0 cannot rank these sites" survives every subset tried; the claim "MPA-0 cannot rank these sites" holds for the eight (bonded and weakly bound together) and does not hold for the bonded six, where its error is close to a constant offset; its failure is the step between bonded and weakly bound structures (MPA-0 errors -0.92 to -1.35 eV on the bonded, -0.36 and -0.48 on the physisorbed). This was found by attacking the headline, not predicted, and it is in the report.

What the check does not do: it does not test whether PBE, D3, a model or the choice of structures is right, and it re-uses the same QE inputs and the same MACE libraries (a different route to them, not a different code). The D3 contributions quoted in the report (section 7 and 10 numbers) rest on `checks/check_batch_d.py` and `checks/check_batch_e.py` (51 and 36 checks), not on `checks/check_report.py`.
