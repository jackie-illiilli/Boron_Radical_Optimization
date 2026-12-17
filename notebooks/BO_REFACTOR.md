# Stage-specific optimization notebooks

Refactoring notes, 2026-11-18. The refactoring itself did not validate historical selections.

## Entry points

| Notebook | Default training snapshot | Target substrate / site | Prior-stage gates |
|---|---|---|---|
| `01_BO_meta.ipynb` | Initial 50 conditions, 00000 | 5000 / 15 | None |
| `02_BO_ortho.ipynb` | 00007 | 5001 / 19 | meta |
| `03_BO_para.ipynb` | 00013 | 5002 / 17 | meta, ortho |
| `04_BO_transfer.ipynb` | 00022 (editable source-domain example) | 5002 / 17 by default | Configure for the transfer experiment |

Each notebook loads its own configuration and training data, enumerates feasible conditions, applies activity filters, fits the model, scores candidates and exports a batch. Shared routines are in `bo_workflow.py`.

The meta notebook defaults to `MODE="initial"`. It calls `MaxMinPicker.LazyPick(distanceij, len(target_idx), 50, firstPicks=[0])` with distance `1 - generate_similarity(i, j)`, using the original fingerprint settings and enumeration order. This diversity design uses the full original library without measured yields, DFT caches, custom candidates or exclusions. It exports the picker, 50 conditions and a blank results sheet. After measurement, set `MODE="optimize"` and configure the training files. Historical agreement of the initial picks was not checked during the refactor.

Each run proposes one batch. After measurement, update `training_files` with the latest cumulative workbook or nonoverlapping source and target batches. Fit on complete records and leave unmeasured yields missing.

## Transfer to a different boryl radical

Specify the target borane identities in `target_borane_ids`. The substrate example with ID 5003 does not define the borane to use.

Existing boranes can use cached descriptors. For new boranes:

1. Provide a `candidate_csv` containing at least `B_Index`, `S_Index`, `ini_Index`, `sol_Index` and `eqs`. The substrate and site come from the configuration.
2. Provide a pickle mapping new IDs to vectors in `additional_reagent_descriptors`. Match the order and length of the 11 original borane descriptors. Existing IDs are protected, and this workflow assumes DFT descriptors have already been calculated.
3. Configure source records and measured target records in `training_files`. When only source measurements exist, use the source model to propose the first target batch. Record predictions separately from measurements.

The default workflow can run without the local `Data/Iteration2/` folder. Transfer to another substrate also requires site descriptors and an updated substrate/site configuration.

## Comparison with the historical selection code

- Rank directly by mean + beta × standard deviation (default beta = 1).
- For CatBoost `RMSEWithUncertainty`, take the square root of the variance output. Set `uncertainty_term='legacy_variance'` to investigate the historical sum using variance. Historical batch agreement needs separate verification.
- Exclude infeasible candidates, preceding active windows and conditions already measured for the same substrate and site. Break ties by stable candidate ID. The historical implementation used a score offset of 1000.
- Ortho and para refit preceding classifiers using the training data, substrate and site specified in `prior_stage_gates`. Check the resulting boundaries when comparing against the archived historical masks.
- Set `exclude_borane_ids` and `exclude_solvent_ids` using unavailable chemical IDs. Both lists default to empty. Historical positional indices require mapping to chemical IDs first.

## Modelling and Validation

`notebooks/05_modelling_validation.ipynb` loads data, runs regression and classification CV, and explores feature importance. The shared evaluation code computes regression metrics from fitted models. Confusion matrices retain counts. The main CV uses the original features independently of retrospective selection.

Use `06_reproduce_model_results.ipynb` for the historical checkpoint scores and `python notebooks/benchmark.py trajectory` from the repository root for the cumulative SI scores. Both use split seed 1.

## Outputs

Each optimization run writes predictions, exclusions, recommendations, a blank measurement sheet, the CatBoost model and its configuration to `outputs/bo/<stage>/<timestamp>/`. Validation writes to `outputs/modelling_validation/<timestamp>/`. Historical experiments, pickers and masks retain their original paths.
