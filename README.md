# Diabetes mellitus and Zika virus infection are associated with testicular dysfunction and penile cavernous remodeling in mice

Code, input structures and outputs of the in silico analyses (mechanistic model and molecular docking) that accompany the study of experimental diabetes and Zika virus (ZIKV) infection in the male reproductive system of mice. Experimental (in vivo) data are not part of this repository.

## Contents

| Folder | Content |
|---|---|
| `model/` | Mechanistic ODE model of the testis and the penis, pattern-oriented calibration, analysis of the accepted parameter sets and figures |
| `model_verification/` | Sensitivity checks of the held-out prediction, of the interaction scales and of the structural assumptions |
| `docking/` | Docking pipeline for six targets and 16 compounds with AutoDock Vina and Vinardo, with inputs and outputs |

## Requirements

Python 3.12 and the packages in `requirements.txt`:

```
pip install -r requirements.txt
```

The docking pipeline also uses three command-line tools:

- AutoDock Vina 1.2.7, placed at `docking/bin/vina.exe`
- Open Babel (`obabel`)
- Meeko command-line tools (`mk_prepare_receptor.exe`, `mk_prepare_ligand.exe`)

The scripts were run on Windows 11. Steps that only analyse the stored outputs (`04` to `06`, `09` and `10`) do not need Vina.

## Model

```
cd model
python calibrate.py
python analysis.py
python figures.py
cd ../model_verification
python sensitivity_checks.py
```

`calibrate.py` draws 120,000 parameter sets from the priors in `model.py` (seed 260805) and keeps those that reproduce the direction and the relative order of the experimental effects listed in `observed_pattern.csv`. Two variants run on the same draws: without (M0) and with (M1) an explicit co-exposure term. The model has five conditions: control (C), diabetes (D), ZIKV (Z), diabetes + ZIKV (DZ) and a simulated dexamethasone-only condition (DEX) that is not part of the experimental design. Results are written to `model/results/` and figures to `figures/`.

## Docking

Run from `docking/00_scripts`:

```
python 01_prepare_receptors.py
python 02_prepare_ligands.py
python 03_run_docking.py
python 04_analyze.py
python 05_revalidation_specificity.py
python 06_supp_figures.py
python benchmark_scoring.py
python validate_runs.py
```

| Script | Purpose |
|---|---|
| `targets.py` | Targets, compound panel, box and sampling constants |
| `01_prepare_receptors.py` | Keeps the selected chains and cofactors, removes waters, additives and the reference ligand, adds missing atoms and hydrogens at pH 7.4 with PDBFixer, converts to PDBQT and writes the search boxes |
| `02_prepare_ligands.py` | SMILES from RCSB (reference ligands) and PubChem (panel), protonation at pH 7.4, 3D embedding and conversion to PDBQT; `--offline` takes the SMILES from the stored `smiles.json`, `--only NAME ...` limits the compounds |
| `03_run_docking.py` | Redocking of the six co-crystallized ligands and docking of the 16 compounds at the six targets, three seeds each; resumable |
| `04_analyze.py` | Redocking RMSD, per-ligand affinities, interaction profiles |
| `05_revalidation_specificity.py` | Position of the near-native pose in the ranking, size-corrected specificity matrix, recovery of the known target of 12 compounds |
| `06_supp_figures.py` | Supplementary Figures S1 and S2 |
| `benchmark_scoring.py` | Redocking with the Vina and Vinardo scoring functions |
| `validate_runs.py` | Integrity check of the docking outputs (`--delete` removes files that fail) |

### Vinardo and comparison with Vina

```
python 03_run_docking_vinardo.py
python 04_analyze_vinardo.py
python 05_revalidation_specificity_vinardo.py
python 09_compare_vina_vinardo.py
python 10_figure_vina_vs_vinardo.py
```

`03_run_docking_vinardo.py` repeats the whole docking with `--scoring vinardo`; `--targets` and `--cpu` split the work between processes. The comparison uses ranks and RMSD only, because the absolute scores of the two functions are on different scales. Its tables and figure are written to `docking/05_results/vina_vs_vinardo/`.

### Protocol

- Targets: PDE5A1 (1UDT), eNOS (3NOS), CYP11A1 (3N9Y), CYP17A1 (3RUK), ZIKV NS2B-NS3 protease (5H6V) and ZIKV NS5 methyltransferase (5KQR); rigid receptors with the catalytic cofactors kept.
- Search box: centred on the co-crystallized ligand with 6 Å of padding and a minimum edge of 22.5 Å.
- Exhaustiveness 16, nine modes, seeds 260805, 191002 and 420042.
- Affinity of a compound at a target: mean over the seeds of the best score.
- Redocking criterion: symmetry-corrected heavy-atom RMSD of 2 Å or less.

### Folders in `docking/`

| Folder | Content |
|---|---|
| `00_scripts` | Scripts |
| `01_raw_pdb` | Structures from the Protein Data Bank |
| `02_receptors` | Prepared receptors, reference ligands and `box.json` |
| `03_ligands` | Prepared ligands (`pdbqt`, `sdf`, `smiles.json`) |
| `04_docking`, `04_docking_vinardo` | Poses and Vina logs per target |
| `05_results`, `05_results_vinardo` | Result tables |

## Outputs

The stored outputs were produced by these scripts with the seeds above. Re-running a script overwrites them.

## License

The code is released under the MIT License (see `LICENSE`). Structures, tables and other data files derive from public sources (RCSB PDB, UniProt, ChEMBL, STRING, Reactome, CTD) and remain subject to the terms of those resources.
