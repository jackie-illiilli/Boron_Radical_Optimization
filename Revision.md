# Revision code and results

Run commands from the repository root. Use Python 3.12 with the dependencies in [requirements-revision.txt](notebooks/requirements-revision.txt). The archived analysis uses the local prediction file and does not need a GPU, Chemprop or scikit-fingerprints.

## Rebuild Tables S12 and S13

```bash
python notebooks/benchmark.py list
python notebooks/benchmark.py archive
```

The first command prints all 38 representations in SI order. The second checks every held-out record against the [SI data](Data/revision/benchmark_summaries/README.md) and rebuilds both tables, site distributions and retrospective ablation results without training. It writes to `outputs/revision/SI_38/si_259/archive/`. Compare with the checked-in [Table S12](Data/revision/benchmark_summaries/Table_S12.csv) and [Table S13](Data/revision/benchmark_summaries/Table_S13.csv).

| Study | Entry point | Data and output |
|---|---|---|
| R1.1 and R4, new conditions | [08 · selection](notebooks/08_Revision_low_activity_selection.ipynb) | Stage-specific predictions, MaxMin selection of low predictions, a separate 20–30% band and five high predictions per stage. Experimental results are reported in S20–S25. |
| R1.3–5 and R3.3, historical performance | [06 · reproduction](notebooks/06_reproduce_model_results.ipynb) and [revision_models.py](notebooks/revision_models.py) | 23 cumulative datasets, split seed 1, S14–S16 and Fig. 3b. Outputs in `outputs/revision/reproduction/`. |
| R1.6 and R4, feature importance | [05 · validation and importance](notebooks/05_modelling_validation.ipynb), [feature-count check](notebooks/revision/features.py), [component check](notebooks/revision/roles.py) | SI §7. The two retrospective checks use the same folds as S12. They are separate from the 38 representations. |
| R3.1, representation comparison | [benchmark.py](notebooks/benchmark.py) and the four notebook groups below | S12 and response table R3.1a. Use the three reference rows for the response. |
| R3.1, direct S3 optimization | [15b · round 8 replay](notebooks/Revision_15b_S3_multitarget_corrected_UCB.ipynb) and [measured-outcome summary](notebooks/summarize_s3_multitarget.py) | [Initial 50, eight plans and eight returns](Data/revision/S3_multitarget/). S26–S27 and `outputs/revision/S3_multitarget_final/`. |
| R3.2, outcome and descriptor distributions | [Reconciled records](Data/revision/benchmark_summaries/reference_inputs/SI_backfill_270.csv) and [feature schema](notebooks/feature_schema.json) | Use [site distributions](Data/revision/benchmark_summaries/site_distribution.csv) for the 111 meta, 58 ortho and 90 para records in SI §6.1. The stage endpoints below use cumulative datasets. |
| R3.4, sensitivity to fold assignment | [09 · stage endpoints](notebooks/Revision_09_stage_seed_robustness.ipynb) | S13 and response table R3.3. The first 120, 180 and 270 scheduled conditions yield 111, 169 and 259 records after reconciliation. |

## Table S12 catalog

[The catalog](notebooks/revision/catalog.csv) fixes the model identifiers, labels, order and group membership. Installing a new fingerprint implementation does not expand the study.

| Group | Count | Notebook and implementation |
|---|---:|---|
| `base` | 3 | [10 · reference encodings](notebooks/Revision_10_representation_benchmarks.ipynb) and [fit.py](notebooks/revision/fit.py). Original DFT with numerical loading, DFT with one-hot loading, and all one-hot. |
| `skfp` | 7 | [12 · reagent fingerprints](notebooks/Revision_12_skfp_benchmarks.ipynb). This group contains the single Morgan representation, radius 2 and 2,048 bits. |
| `extended` | 27 | [13 · additional fingerprints and descriptors](notebooks/Revision_13_remaining_fingerprints_3D.ipynb). [fingerprints.py](notebooks/revision/fingerprints.py) defines both fingerprint groups and the RDKit conformer workflow. |
| `chemprop` | 1 | [14 · graph model](notebooks/Revision_14_chemprop_benchmarks.ipynb) and [graph.py](notebooks/revision/graph.py). Three independent D-MPNN encoders, depth 3, width 300, 50 epochs. |

The 34 fingerprint or descriptor models and Chemprop encode the borane, initiator and thiol separately. Site, solvent and loading are one-hot in all 35. Encoders are fitted on training rows. [structures.py](notebooks/revision/structures.py) resolves the reagent identities. The first 37 models use CatBoost.

### Data and scoring

- [revision_config.json](notebooks/revision_config.json) fixes the training seed at 0. Historical validation uses a single shuffled five-fold split with seed 1 at each checkpoint. Repeated validation uses split seeds 1 through 10. Even seed 1 uses different records in the two analyses. Use notebook 06 to reproduce the historical curve.
- [Data/Iteration](Data/Iteration/README.md) contains the stage history. Snapshot 22 uses the [frozen workbook](Data/revision/benchmark_summaries/reference_inputs/Result_sum_00022.xlsx) from commit `0f58c00`. Its checksum is verified before loading. The live workbook includes later updates. The historical model used 257 of 270 scheduled records and 82 columns at the final checkpoint. Two untested borane 17 conditions were coded as zero from ortho round 1. Both are excluded by [si_data.py](notebooks/revision/si_data.py).
- [summary.py](notebooks/revision/summary.py) verifies split membership, record identifiers, stage and observed yield. It rejects unknown or missing model/snapshot pairs, duplicate rows, incomplete folds and non-finite predictions. [The archived file](Data/revision/benchmark_summaries/held_out_predictions.csv.gz) contains 98,420 predictions for S12 plus 2,800 for the earlier DFT endpoints. S13 reuses the final DFT predictions. The main audit covers 2,000 folds. The [ablation checks](Data/revision/benchmark_summaries/SI_ablation.csv) cover 400 folds independently.
- Score raw predictions in each held-out fold, average the five scores per seed and report the mean and sample SD across ten seeds. The [S12 statistics](Data/revision/benchmark_summaries/SI_benchmarks.csv) and [S13 statistics](Data/revision/benchmark_summaries/SI_endpoints.csv) retain full precision. Round both mean and SD directly to three decimals for R² and two for MAE in yield percentage points. The output directory also contains per-fold and per-seed metrics and a run manifest.

## Refit the models

The five benchmark notebooks default to archived predictions. Set `REFIT = True` in the setup cell or set the environment variable `REVISION_REFIT=1` before launching Jupyter to train that group. The CLI below is equivalent. Run the groups separately when the optional packages require different environments.

```bash
python notebooks/benchmark.py fit base --jobs 4
python notebooks/benchmark.py fit skfp --jobs 4
python notebooks/benchmark.py fit extended --jobs 4
python notebooks/benchmark.py fit chemprop
python notebooks/benchmark.py fit stages --jobs 4
python notebooks/benchmark.py summarize
```

- The two fingerprint groups require [requirements-skfp.txt](notebooks/requirements-skfp.txt), which pins the scikit-fingerprints source and RDKit. Install it separately if its NumPy constraints conflict with the core environment. GETAWAY uses the saved reference vectors because regeneration varied between runs. The graph run used Chemprop 2.2.3, Lightning 2.5.2 and PyTorch 2.7.1 with CUDA 12.6.
- `python notebooks/benchmark.py fit all --jobs 4` runs all groups and the final audit when all dependencies are available. The `stages` group shares the final DFT folds with `base`. Checkpoints in `outputs/revision/SI_38/si_259/refit/folds/` are reused on restart. For a new configuration, start with a new or empty refit directory.
- `summarize` reads only refitted folds and writes `outputs/revision/SI_38/si_259/refit/results/`. It requires all 38 final representations and both earlier DFT endpoints. Archived predictions are never used to fill missing refits.

## Cumulative evaluation and experiment selection

Run `python notebooks/benchmark.py trajectory` for the 23 cumulative fits using finalized SI data. The first six checkpoints use 44 condition descriptors. Subsequent checkpoints use 82 descriptors. Split seed 1 is fixed throughout. The summary, predictions and plots go to `outputs/revision/SI_38/si_259/trajectory/`. The original workbook series in notebook 06 has its own output folder.

For direct S3 optimization, the first four rounds also used 38 constant site descriptors. Notebook 15b uses the 44 condition descriptors used from round 5 onward. The eight plans and returns document the actual sequence.

Notebook 08 uses the original selection inputs, including frozen snapshot 22. It writes low and intermediate selections to a new `outputs/revision/Revision_low_activity_*/` directory and high predictions to a new `outputs/revision/Revision_top5_*/` directory. The fingerprint used for MaxMin diversity selection is independent of the representations evaluated in S12.

```bash
python notebooks/run_notebooks.py --only reproduction
python notebooks/summarize_s3_multitarget.py
python notebooks/run_notebooks.py Revision_15b_S3_multitarget_corrected_UCB.ipynb
```

For fresh SI §7.1 fits on the same 259 records, run the following from `notebooks/`. Results are written under `outputs/revision/SI_38/si_259/R4_feature_check/` and `R4_role_check/`.

```bash
python -m revision.features
python -m revision.roles
```
