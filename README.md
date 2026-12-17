# Reactivity-guided hierarchical active learning enables programmable radical dechlorination of polychloroarenes

---

[![DOI](https://zenodo.org/badge/969837101.svg)](https://doi.org/10.5281/zenodo.21897320)

This repository contains the data, notebooks, and helper code used for the manuscript:

**Reactivity-guided hierarchical active learning enables programmable radical dechlorination of polychloroarenes**

The project combines physical-organic reaction descriptors with hierarchical active learning to identify stage-specific conditions for selective C-Cl activation in polychloroarenes.

## Search-space definition

The nominal library contained 222,768 combinations of 26 borane–Lewis base candidates, 14 thiols, 17 solvent systems, 9 initiators and 4 borane loadings. Two unavailable boranes reduced the feasible space to 205,632 conditions. The hierarchical campaign recorded 270 conditions. The final archived model used 257 records after excluding 13 incomplete records. The historical archive retains two zero codes for untested borane 17 conditions. The retrospective validation uses 259 SI records and excludes both conditions.

## Repository layout

```text
.
|-- Revision.md                      # Review questions, model catalog and run commands
|-- notebooks/01–04                  # Stage-specific BO and transfer notebooks
|-- notebooks/00_calculate_physorg.ipynb          # Descriptor provenance; DFT reruns are optional
|-- notebooks/05_modelling_validation.ipynb       # Regression, classification and feature importance
|-- DFTStructureGenerator/           # Local DFT/structure/descriptor utilities
|-- Data/
|   |-- Reactants.csv                # Original reagent list
|   |-- Processed_Reactants.csv      # Curated reagents and descriptor metadata
|   |-- PhysOrgdes_new.pkl           # Physical-organic reagent descriptors
|   |-- Cldes_new.pkl                # Chloroarene/site descriptors
|   |-- Fingerprint.pkl              # Fingerprint baseline descriptors
|   |-- Iteration/                   # Original recommendations and feedback
|   `-- revision/                    # SI data, predictions and direct S3 campaign
|-- Figure/                          # Manuscript figures
|-- environment.yml                  # Reproducible conda environment
|-- requirements.txt                 # Core pip dependencies
`-- requirements-dft-optional.txt    # Optional descriptor-regeneration dependencies
```

## System requirements

### Core workflow

- Python 3.12; the environment is named `main_py3_12`.
- Dependency versions and compatibility ranges are specified in `environment.yml` and `requirements.txt`.
- No GPU or other non-standard hardware is required. The archived benchmark and model-validation workflow run on a conventional 64-bit desktop CPU; 8 GB RAM is recommended.
- The code has been tested on Windows 10 Pro 64-bit, build 19045. A fresh installation from `environment.yml` was verified with Python 3.12.13, NumPy 1.26.4, pandas 2.3.3, openpyxl 3.1.5, scikit-learn 1.6.1, CatBoost 1.2.7, RDKit 2024.09.6, Matplotlib 3.10.9, seaborn 0.13.2, tqdm 4.70.0, JupyterLab 4.6.3, Notebook 7.6.2, and ipykernel 6.31.0.
- Linux and macOS have not yet been independently tested.

### Optional workflows

- Descriptor regeneration requires `requirements-dft-optional.txt`, xTB/CREST, Gaussian, and access to the original quantum-chemistry files and paths. External quantum-chemistry executables are not bundled or licensed by this repository.
- The default manuscript-level reproduction starts from the included descriptor caches and does not require xTB, CREST, Gaussian, a GPU, or a computing cluster.

## Installation guide

Clone or unpack the repository, open a terminal in its root directory, and create the conda environment:

```bash
conda env create -f environment.yml
conda activate main_py3_12
```

If an environment with that name already exists, update it instead:

```bash
conda env update -n main_py3_12 -f environment.yml --prune
conda activate main_py3_12
```

Alternatively, with an existing Python 3.12 installation:

```bash
python -m pip install -r requirements.txt
```

On a normal desktop with a broadband connection, the core conda installation is expected to take approximately 10-20 minutes. A clean Windows test took about 6 minutes; package-download speed and cache state are the main sources of variation. Installation does not compile project-specific native code.

Start notebooks from the repository root so that relative paths resolve correctly:

```bash
jupyter lab
```

## Quick reproduction

From the repository root, rebuild the reported results using the included predictions and experimental records.

```bash
python notebooks/benchmark.py archive
```

The command verifies 101,220 predictions across 2,000 folds, then writes 38 rows for Table S12 and three cumulative endpoints for Table S13. It also rebuilds the site distributions and descriptor ablations. See the generated files in `outputs/revision/SI_38/si_259/archive/`. The archived results require no graph training or descriptor generation.

## Running the workflow on compatible data

For data that use the included reagent and chloroarene descriptor caches, prepare an `.xlsx` file with one experimental condition per row and the following columns:

| Column        | Meaning                                                 | Requirement                            |
| ------------- | ------------------------------------------------------- | -------------------------------------- |
| `B_Index`   | Borane-Lewis base index from`Processed_Reactants.csv` | Required                               |
| `eqs`       | Borane loading in equivalents                           | Required                               |
| `S_Index`   | Thiol index                                             | Required                               |
| `ini_Index` | Initiator index                                         | Required                               |
| `sol_Index` | Solvent-system index                                    | Required                               |
| `Cl_Index`  | Chloroarene descriptor index                            | Required for manuscript substrates     |
| `Cl_Atomid` | Target chlorine-site atom index                         | Required for site-specific entries     |
| `yield`     | Experimental yield in percent                           | Required for model training/validation |
| `sol_name`  | Human-readable solvent label                            | Optional; ignored by the model         |

All categorical indices must exist in `Data/Processed_Reactants.csv`, `Data/PhysOrgdes_new.pkl`, or `Data/Cldes_new.pkl`. Then construct the feature matrix with:

```python
import pickle
from DFTStructureGenerator import B_N_Cl

with open("Data/PhysOrgdes_new.pkl", "rb") as handle:
    reagent_descriptors = pickle.load(handle)
with open("Data/Cldes_new.pkl", "rb") as handle:
    chloroarene_descriptors = pickle.load(handle)

X, y = B_N_Cl.descriptor_generator(
    "path/to/your_results.xlsx",
    reagent_descriptors,
    chloroarene_descriptors,
)
```

New reagents or substrates that are absent from the caches require descriptor generation. That advanced path depends on external quantum-chemistry software and must be configured for the user's local installation; it is documented for provenance in `notebooks/00_calculate_physorg.ipynb` but is not part of the standard reproduction workflow.

## Revision model evaluation

[Revision.md](Revision.md) maps reviewer questions to the code and data for [Table S12](Data/revision/benchmark_summaries/Table_S12.csv), [Table S13](Data/revision/benchmark_summaries/Table_S13.csv), the descriptor analyses and direct S3 optimization. The [SI data guide](Data/revision/benchmark_summaries/README.md) describes the 259 labels, including 11 trace or upper-limit codes. See the [training instructions](Revision.md#refit-the-models) for fresh fits.

## Manuscript-result reproduction

### 1. Descriptor provenance

`notebooks/00_calculate_physorg.ipynb` documents how reactant descriptors and fingerprint caches were generated. For standard reproduction, run only the cache-based analysis paths. Do not run the xTB/Gaussian sections unless the external programs, source calculation files, and local paths have been configured.

### 2. Hierarchical active-learning recommendation

Use the four independent entries in `notebooks/`: `01_BO_meta.ipynb`, `02_BO_ortho.ipynb`, `03_BO_para.ipynb`, and `04_BO_transfer.ipynb`. Each exposes its own training data, target site, exclusions, acquisition settings, and output step. Shared implementation is in `notebooks/bo_workflow.py`.

See [BO refactoring notes](notebooks/BO_REFACTOR.md) for configuration, migration inputs and differences from the legacy selection implementation. The 2026-11-18 refactoring has not been executed or validated.

### 3. Model validation and interpretation

Open `notebooks/05_modelling_validation.ipynb` and run the core CatBoost sections using `Data/revision/benchmark_summaries/reference_inputs/Result_sum_00022.xlsx`, `Data/PhysOrgdes_new.pkl`, and `Data/Cldes_new.pkl`. The fixed settings are five shuffled folds (`random_state=1`) and CatBoost models with 10,000 iterations, depth 2, and `random_seed=0`.

Expected core regression results are mean R2 approximately 0.701 and mean MAE approximately 9.68 percentage points. Subsequent cells generate:

- `selected_feature_correlations.csv`
- `exploratory_feature_importance.csv`
- `exploratory_feature_importance.png`

These files are saved in a new run directory under `outputs/modelling_validation/`.

### 4. Cumulative evaluation

Run `python notebooks/benchmark.py trajectory` to evaluate the 23 scheduled prefixes using finalized SI labels and split seed 1. The stage endpoints have 111, 169 and 259 records. Use [notebook 06](notebooks/06_reproduce_model_results.ipynb) only for the historical series with 110, 167 and 257 records. The [notebook index](notebooks/README.md) separates these fits from the ten-seed results.

## Data notes

See the [experimental round and file index](Data/Iteration/README.md) for batch sheets, cumulative measurements, selection indices and stage filters.

- `Data/Iteration/first_Data.csv` contains the initial 50 diversity-selected conditions.
- `Data/Iteration/data_*.csv` contain recommended experimental batches from the main hierarchical search.
- `Data/Iteration/Result_sum_*.xlsx` contain cumulative experimental results used for model fitting.
- `Data/Iteration/drop_n.pkl` and `drop_p.pkl` store masks for excluding stronger reactivity windows.

## Code and data availability

An immutable release of the source code, notebooks, cached descriptors, and supporting data is archived on Zenodo at [https://doi.org/10.5281/zenodo.21897320](https://doi.org/10.5281/zenodo.21897320). The GitHub repository remains private during manuscript preparation; its public URL will be added here and to the manuscript before publication.

The source code is released under the OSI-approved BSD 3-Clause License. See `LICENSE` for the complete terms.

## Version-control hygiene

Generated runtime folders such as `catboost_info/`, `outputs/`, Python bytecode caches, office lock files, and scratch outputs are ignored by git. Source code, notebooks, manuscript-facing data, descriptor caches, and figures required for reproduction should remain version controlled.
