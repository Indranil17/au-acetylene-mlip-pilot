# Provenance of the files that are not in this repository

None of the files below are redistributed here. Check each licence before you copy them anywhere.

## Pseudopotentials

Source: https://pseudopotentials.quantum-espresso.org/upf_files/ (pslibrary 1.0.0, PAW, scalar relativistic, PBE). Header facts read from the files:

| File | Element | Valence electrons | Core correction | Header cutoffs (Ry) | sha256 |
|---|---|---|---|---|---|
| `Au.pbe-n-kjpaw_psl.1.0.0.UPF` | Au | 11 | yes | wfc 41, rho 364 | `66d989cca647c024b22c317231b68409c86a00568ea7c84ca96e170f6c0f0294` |
| `C.pbe-n-kjpaw_psl.1.0.0.UPF` | C | 4 | yes | wfc 40, rho 326 | `8a25fbf64c4fa257c68c01dc9a96e5b23c6a5ac0b09f45f271e1c946a65ed657` |
| `H.pbe-kjpaw_psl.1.0.0.UPF` | H | 1 | no | wfc 46, rho 221 | `dd48be99c7a91c4163ed123cdac938af189a9f62f382c41e3f664d00a586839d` |

The runs used 50 Ry for the wavefunctions and 400 Ry for the density, checked at a second cutoff on the test cell before the batches. The inputs read them from `pseudo_dir = '../pseudo'`, a folder next to the calculation folders.

## Quantum ESPRESSO

Version 7.5. D3(BJ) was added after the SCF; the Quantum ESPRESSO term was compared with `torch-dftd` (largest difference 0.023 meV, claim 11 in [CLAIMS.md](../CLAIMS.md)).

## MACE models

| Model | File | Note |
|---|---|---|
| MP-0 (medium) | `20231203mace128L1_epoch199model` | read from the MACE cache (`~/.cache/mace`); 89 elements including Au |
| MPA-0 (medium) | `mace-mpa-0-medium.model`, 79,462,305 bytes, sha256 `75428afe3a1d7d8062e19bcaabd5c433623cabf308242ec9fb493e38604fb638` | https://github.com/ACEsuit/mace-mp/releases/download/mace_mpa_0/mace-mpa-0-medium.model ; one head, `default`; 89 elements including Au; no official checksum was compared (none found). Put it in `weights/` |
| MH-1 | `mace-mh-1.model` | read from the MACE cache; heads `matpes_r2scan`, `mp_pbe_refit_add`, `spice_wB97M`, `oc20_usemppbe`, `omol`, `omat_pbe`; 89 elements including Au. Only `omat_pbe` and `oc20_usemppbe` are used here |

The weights files are unpickled (`torch.load(weights_only=False)`), which runs code stored in the file. Run the scripts in isolated mode (`python -I`) and take the files only from the sources above.
