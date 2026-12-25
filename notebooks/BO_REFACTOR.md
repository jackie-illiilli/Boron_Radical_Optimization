# Stage-specific Bayesian optimization workflow

This guide documents the configuration, input structure, and outputs of the modular stage-specific optimization notebooks (`01`–`04`) backed by `bo_workflow.py`.

## Entry points

| Notebook | Default training snapshot | Target substrate / site | Prior-stage gates |
|---|---|---|---|
| `01_BO_meta.ipynb` | Initial 50 conditions, 00000 | 5000 / 15 | None |
| `02_BO_ortho.ipynb` | 00007 | 5001 / 19 | meta |
| `03_BO_para.ipynb` | 00013 | 5002 / 17 | meta, ortho |
| `04_BO_transfer.ipynb` | 00022 (editable source-domain example) | 5002 / 17 by default | Configure for the transfer experiment |

Each notebook loads its own configuration and training data, enumerates feasible conditions, applies stage-specific activity filters, fits the surrogate model, scores candidates, and exports the next experimental batch. Shared routines live in `bo_workflow.py`.

The *meta* notebook defaults to `MODE="initial"`, which calls `MaxMinPicker.LazyPick(distanceij, len(target_idx), 50, firstPicks=[0])` using Tanimoto distance (`1 - similarity`) on the 45-dimensional diversity representation (SI Table S9) over the feasible library in [Processed_Reactants.csv](../Data/Processed_Reactants.csv). It exports the 50 initial conditions and a blank results sheet. After experimental measurement, set `MODE="optimize"` and point `training_files` to the measured results table.

Use `si:00000`, `si:00007`, `si:00013`, or `si:00022` in `training_files` to load the initial, *meta*, *ortho*, or full curated experimental dataset through the corresponding checkpoint (and matching prior-stage gates). For new experimental campaigns, supply disjoint batch files or a single cumulative workbook and leave unmeasured yields blank.

## Transfer to a different boryl radical

Specify the target borane identities in `target_borane_ids`. Existing boranes can use the included descriptor caches directly. For new boranes:

1. Provide a `candidate_csv` containing at least `B_Index`, `S_Index`, `ini_Index`, `sol_Index`, and `eqs`. Substrate and site indices are specified in the notebook configuration.
2. Provide a pickle file mapping new IDs to descriptor vectors in `additional_reagent_descriptors`, matching the order and length of the 11 borane descriptors (SI Table S8).
3. Configure source records and measured target records in `training_files`. When only source measurements exist, the source model proposes the first target batch; record predictions separately from experimental outcomes.

Transfer to another chlorinated substrate likewise requires computing the corresponding 38 substrate/site descriptors and updating the substrate/site configuration.

## Acquisition and filtering settings

- **Acquisition function:** Candidates are ranked by Upper Confidence Bound (`UCB = mean + beta × standard deviation`, default `beta = 1.0`) using CatBoost `RMSEWithUncertainty` (taking the square root of the predicted variance output).
- **Admissibility and duplicate exclusion:** Infeasible combinations, conditions flagged as active (>20% yield) by preceding-stage classifiers, and conditions already measured for the target substrate and site are excluded prior to ranking. Ties are broken deterministically by `candidate_id`.
- **Prior-stage gates:** *Ortho* and *para* notebooks reconstruct preceding-stage activity classifiers from the training data and substrate/site definitions specified in `prior_stage_gates`. Archived stage exclusion masks (`drop_n.pkl`, `drop_p.pkl`) are also provided under `Data/Iteration/` (see [drop_masks.md](../Data/Iteration/drop_masks.md)).
- **Custom exclusions:** Set `exclude_borane_ids` or `exclude_solvent_ids` using chemical IDs from `Processed_Reactants.csv` to omit additional reagents if needed.

## Modelling and validation

`notebooks/05_modelling_validation.ipynb` runs five-fold regression and activity-classification validation (seed-1 diagnostic run) and performs correlation-filtered CatBoost feature-importance analysis (retaining 36 descriptors; SI Section 7).

Use `06_reproduce_model_results.ipynb` or `python notebooks/benchmark.py trajectory` from the repository root to reproduce the ten-repeat five-fold cross-validation curves for Fig. 3b and SI Tables S14–S16.

## Outputs

Each optimization run writes predictions, exclusion audits, selected recommendations, a blank measurement sheet, the trained CatBoost model, and its configuration to `outputs/bo/<stage>/<timestamp>/`. Validation runs write to `outputs/modelling_validation/<timestamp>/`. Archived campaign batch sheets and workbooks are stored in [Data/Iteration/](../Data/Iteration/README.md).
