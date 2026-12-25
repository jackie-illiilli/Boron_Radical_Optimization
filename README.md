# Reactivity-guided hierarchical active learning enables sequential radical dechlorination of polychloroarenes

[![DOI](https://zenodo.org/badge/github/1511150942.svg)](https://doi.org/10.5281/zenodo.25625060)
This repository contains the experimental records, molecular descriptors, notebooks and supporting code for the study. The project combines physical-organic descriptors with hierarchical active learning to identify stage-specific conditions for selective C–Cl activation in polychloroarenes.

## Search-space definition

The nominal library contained 222,768 combinations of 26 borane–Lewis base candidates, 14 thiols, 17 solvent systems, 9 initiators and 4 borane loadings. Two unavailable boranes (boranes 3 and 17) reduced the feasible space to 205,632 conditions. The hierarchical campaign scheduled 270 conditions (50 initial MaxMin selections followed by 7 meta, 6 ortho, and 9 para batches of 10), yielding 259 complete experimental records used for modeling and cross-validation (11 conditions had no reported outcome due to inaccessible reagents or solvent boiling-point limits).

## Repository layout

```text
.
|-- Revision.md                      # Review questions, model catalog and run commands
|-- notebooks/01–04                  # Stage-specific BO and transfer notebooks
|-- notebooks/00_calculate_physorg.ipynb          # Descriptor provenance; DFT reruns are optional
|-- notebooks/05_modelling_validation.ipynb       # Regression, classification and feature importance
|-- notebooks/06_reproduce_model_results.ipynb    # Checkpoint reproduction and curve plotting
|-- notebooks/benchmark.py                        # CLI for 37-representation and 10-seed trajectory benchmarks
|-- notebooks/run_notebooks.py                    # Sequential fresh-kernel notebook runner
|-- DFTStructureGenerator/           # Local DFT/structure/descriptor utilities
|-- Data/
|   |-- Reactants.csv                # Legacy input for notebook 00
|   |-- Processed_Reactants.csv      # Campaign reagents and descriptor metadata
|   |-- Processed_Reactants_backup.csv  # Additional historical structure lookups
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

From the repository root, reproduce all reported cross-validation trajectories, representation benchmarks, and notebook outputs using the archived experimental records and precomputed descriptor tables:

```bash
python notebooks/benchmark.py trajectory
python notebooks/benchmark.py archive
python notebooks/run_notebooks.py --only reproduction
```

- `benchmark.py trajectory` evaluates ten-repeat five-fold cross-validation across all 23 checkpoints (Fig. 3b and SI Tables S14–S16; final round 9: mean R² = 0.733 ± 0.019, MAE = 9.25 ± 0.23 pp). Add `--refit --jobs 4` to retrain all 1,150 folds from scratch.
- `benchmark.py archive` checks 98,630 held-out predictions across 1,950 folds and rebuilds all 37 representations for Table S12 (and response Table R3.1), three cumulative stage endpoints for Table S13 (and response Table R3.3), site distributions (Table R3.2), and descriptor ablations under `outputs/revision/SI_37/si_259/archive/`. No graph training or DFT recalculation is required.
- `run_notebooks.py --only reproduction` executes notebook `06` cleanly from top to bottom in a fresh kernel.

## Running the workflow on compatible data

For data that use the included reagent and chloroarene descriptor caches, prepare an `.xlsx` file with one experimental condition per row and the following columns:


| Column      | Meaning                                                 | Requirement                            |
| ------------- | --------------------------------------------------------- | ---------------------------------------- |
| `B_Index`   | Borane–Lewis base index from `Processed_Reactants.csv` | Required                               |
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

[Revision.md](Revision.md) maps reviewer questions to the code and data for [Table S12](Data/revision/benchmark_summaries/Table_S12.csv), [Table S13](Data/revision/benchmark_summaries/Table_S13.csv), the descriptor analyses and direct S3 optimization. The [SI data guide](Data/revision/benchmark_summaries/README.md) documents yield coding and exclusions. See the [training instructions](Revision.md#refit-the-models) for fresh fits.

## Manuscript-result reproduction

### 1. Descriptor provenance

`notebooks/00_calculate_physorg.ipynb` documents how reactant descriptors and fingerprint caches were generated. For standard reproduction, run only the cache-based analysis paths. Do not run the xTB/Gaussian sections unless the external programs, source calculation files, and local paths have been configured.

### 2. Hierarchical active-learning recommendation

Use the four independent entries in `notebooks/`: `01_BO_meta.ipynb`, `02_BO_ortho.ipynb`, `03_BO_para.ipynb`, and `04_BO_transfer.ipynb`. Each exposes its own training data, target site, exclusions, acquisition settings, and output step. Shared implementation is in `notebooks/bo_workflow.py`.

These four notebooks organize the stage-specific active-learning and transfer workflow into sequential, self-contained entries backed by the shared implementation in `notebooks/bo_workflow.py` (see [BO refactoring notes](notebooks/BO_REFACTOR.md) for configuration details). Archived campaign recommendations and experimental outcomes are preserved under `Data/Iteration/` so that running the validation workflow does not overwrite completed experimental batches.

### 3. Model validation and interpretation

[Notebook 05](notebooks/05_modelling_validation.ipynb) uses the [SI extract](Data/revision/benchmark_summaries/reference_inputs/SI_backfill_270.csv) and cached descriptors. It fits CatBoost for 10,000 iterations with depth 2 and training seed 0. The five shuffled folds use split seed 1.

For the single-split seed-1 diagnostic run ([SI_trajectory.csv](Data/revision/benchmark_summaries/SI_trajectory.csv)), the final regression gives R² = 0.757 and MAE = 8.89 percentage points (the manuscript and SI report the ten-repeat five-fold cross-validation mean of R² = 0.733 ± 0.019 and MAE = 9.25 ± 0.23 pp; see Section 4 below). The [independent classifier](Data/revision/benchmark_summaries/SI_classification.csv) gives accuracy 88.42% and F1 0.9133 for activity above 20% yield. Its [held-out predictions](Data/revision/benchmark_summaries/SI_classification_oof.csv) use the same folds. Feature analysis exports the following files.

- `selected_feature_correlations.csv`
- `exploratory_feature_importance.csv`
- `exploratory_feature_importance.png`
- `Correlation_matrix.csv` and `Feature_Importance.csv` for the two figures

Notebook 05 saves these files in a new run directory under `outputs/modelling_validation/`. The [matrix](Data/Correlation_matrix.csv) and [importance table](Data/Feature_Importance.csv) in `Data/` cover the 36 descriptors retained by the full-data correlation filter.

### 4. Cumulative evaluation

[Fig. 3b](Figure/Figure3b_SI.png) shows the best experimental yield and mean R² at each round. The [23 checkpoints](Data/revision/benchmark_summaries/SI_trajectory_10seeds.csv) use ten repeats of five-fold cross-validation. The final mean R² was 0.733 ± 0.019 and MAE was 9.25 ± 0.23 percentage points (mean ± sample SD across repeats). Run `python notebooks/benchmark.py trajectory` to reproduce the figure from held-out predictions or add `--refit` to fit every fold. See [notebook 06](notebooks/06_reproduce_model_results.ipynb) for the seed-1 diagnostic comparison. All 23 checkpoints are evaluated on the curated 259-record experimental dataset mapped to SI Tables S10 and S17–S19.

To redraw [Fig. 3b](Figure/Figure3b_SI.png) and the descriptor figures from the saved tables, run [`python notebooks/si_figures.py`](notebooks/si_figures.py). It writes to `Figure/` without training models. The [S3 summary script](notebooks/summarize_s3_multitarget.py) creates the comparison for Table S27, Fig. S4 and response Fig. R3.1 from measured outcomes.

## Data notes

See the [experimental round and file index](Data/Iteration/README.md) for batch sheets, cumulative measurements and stage filters.

- `Data/Iteration/first_Data.csv` contains the initial 50 diversity-selected conditions.
- `Data/Iteration/data_*.csv` contain recommended experimental batches from the main hierarchical search.
- `Data/Iteration/Result_sum_*.xlsx` preserve cumulative campaign workbooks. Validation, BO, and transfer workflows use the curated [experimental dataset](Data/revision/benchmark_summaries/README.md) through the configured checkpoint.
- `Data/Iteration/drop_n.pkl` and `drop_p.pkl` store masks for excluding stronger reactivity windows.

### Reagent lists

Use [Processed_Reactants.csv](Data/Processed_Reactants.csv) for the campaign search space. It contains 24 available boranes and 17 solvent systems. The two other lists serve different purposes.

- [Reactants.csv](Data/Reactants.csv) is the earlier input for notebook 00. Its 16 solvents include IDs 3005, 3008, 3009 and 3015 and omit the five mixtures 3016–3020 used in the campaign.
- [Processed_Reactants_backup.csv](Data/Processed_Reactants_backup.csv) retains the two unavailable boranes (IDs 3 and 17) that the current table excludes. The backup lacks borane 19, BNCl 1019 and the `error_reason` column. Both processed tables contain the same 17 solvent IDs. The [structure lookup](notebooks/revision/structures.py) loads both files and searches the current table first, then the backup, by reagent type and ID.

### Feature analysis

The full 82-feature model ranks the inputs for exploratory filtering. For every pair with absolute Pearson correlation above 0.90, the less important feature is removed. The refit on 36 retained descriptors ranks `B_HOMO_B` first (17.46%), followed by `C_Cl Bv4radius` (13.82%). Note that the initiator local descriptor column names (`Ini_Charge_N`, `Ini_Bond_N_C`, and `Ini_BV_*`) follow the stored feature schema and correspond to the reactive heteroatom **N** for azo initiators and **O** for peroxide initiators (SI Tables S4 and S8). [Feature importance](Data/Feature_Importance.csv) is sorted in ascending order. The [correlation matrix](Data/Correlation_matrix.csv) follows model input order. Each diagonal cell shows the absolute correlation with yield. Off-diagonal entries show absolute correlations between inputs. Run `python notebooks/si_figures.py` to draw the validation and feature figures from the published tables. The separate 37-input ablation ranks features within each training fold.

### Duplicate files

Two older paths remain available for compatibility. [Meta-Optimization.png](Meta-Optimization.png) is identical to [Figure/Meta-Optimization.png](Figure/Meta-Optimization.png). [Results_n.csv](Data/Results_n.csv) is identical to [Results.csv](Data/Results.csv). Count those 16 records only once.

## Code and data availability

The code, notebooks, cached descriptors and campaign records are publicly available in the [Boron_Radical_Optimization GitHub repository](https://github.com/jackie-illiilli/Boron_Radical_Optimization). Supplementary Tables S20–S25 report the predicted and measured yields for the 45 additional validation experiments.

The source code is released under the OSI-approved BSD 3-Clause License. See `LICENSE` for the complete terms.

## Version-control hygiene

Generated runtime folders such as `catboost_info/`, `outputs/`, Python bytecode caches, office lock files, and scratch outputs are ignored by git. Source code, notebooks, manuscript-facing data, descriptor caches, and figures required for reproduction should remain version controlled.
