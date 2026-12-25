# Revision code and results

The manuscript reports the optimization trajectory in Fig. 3b. The revision compares 37 representations in SI Table S12 and response Table R3.1. SI Table S13 repeats the DFT validation at each stage endpoint. The curves and Tables S14–S16 use ten repeats of five-fold validation. Response Table R3.3 and SI Table S13 report the ten-repeat summary statistics at each stage endpoint.

Run commands from the repository root. Use Python 3.12 with the dependencies in [requirements-revision.txt](notebooks/requirements-revision.txt). The archived analysis requires the local predictions and the SI record extract. It does not require a GPU, Chemprop or scikit-fingerprints.

## Rebuild Tables S12 and S13

```bash
python notebooks/benchmark.py list
python notebooks/benchmark.py archive
```

The first command prints the 37 representations in SI order. The second checks each held-out record against the [SI data](Data/revision/benchmark_summaries/README.md) and rebuilds both tables, site distributions and retrospective ablation results without training. It writes to `outputs/revision/SI_37/si_259/archive/`. Compare with the checked-in [Table S12](Data/revision/benchmark_summaries/Table_S12.csv) and [Table S13](Data/revision/benchmark_summaries/Table_S13.csv).

## Reviewer comments and supporting data

| Study | Entry point | Data and output |
|---|---|---|
| R1.1 and R4, new conditions | [08 · selection](notebooks/08_Revision_low_activity_selection.ipynb) | SI §6.3. Each stage contributed ten MaxMin selections with low predicted yields (Tables S20–S22) and five highest-ranked untested conditions (Tables S23–S25), totaling 45 prospective validation experiments. |
| R1.2–5 and R3.3, campaign design and validation | [Round history](Data/Iteration/README.md), [exclusion masks](Data/Iteration/drop_masks.md), [06 · reproduction](notebooks/06_reproduce_model_results.ipynb) and [revision_models.py](notebooks/revision_models.py) | SI §§4.2–4.3, 5.3 and 6.1. [Fig. 3b](Figure/Figure3b_SI.png) and S14–S16 report the same [23 checkpoints](Data/revision/benchmark_summaries/SI_trajectory_10seeds.csv) with split seeds 1–10. |
| R1.6 and R4, feature importance | [05 · validation and importance](notebooks/05_modelling_validation.ipynb), [feature counts](notebooks/revision/features.py) and [component ablations](notebooks/revision/roles.py) | SI §§7.1–7.2. The two retrospective checks share the S12 folds and are separate from the 37 representations. |
| R3.1, representation comparison | [benchmark.py](notebooks/benchmark.py) and the four notebook groups below | SI §5.4, Table S12 and response Table R3.1 report all 37 representations in the same order. |
| R3.1, direct S3 optimization | [15b · round 8 replay](notebooks/Revision_15b_S3_multitarget_corrected_UCB.ipynb) and [measured outcomes](notebooks/summarize_s3_multitarget.py) | SI §6.4, Tables S26–S27 and response Fig. R3.1. [Initial 50, eight plans and eight returns](Data/revision/S3_multitarget/). Outputs in `outputs/revision/S3_multitarget_final/`. |
| R3.2, outcome and descriptor distributions | [Site distributions](Data/revision/benchmark_summaries/site_distribution.csv) and [feature schema](notebooks/feature_schema.json) | SI §6.1 and response Table R3.2 report quartiles of target yield, `B_spin` and `S_BV_4A` by reaction site. Each record contributes once. |
| R3.4 and R4, sensitivity to fold assignment | [09 · stage endpoints](notebooks/Revision_09_stage_seed_robustness.ipynb) | SI §5.4, Table S13 and response Table R3.3. The three cumulative datasets use the same ten split seeds. |

### Stage endpoints in Fig. 3b and Table R3.3

The first 50 conditions and 7 meta, 6 ortho and 9 para batches of ten give 270 scheduled conditions (S10 and S17–S19). Each checkpoint uses the curated experimental dataset for the conditions scheduled up to that round. Each repeat averages five held-out fold scores. The [curves](Data/revision/benchmark_summaries/SI_trajectory_10seeds.csv) show the mean R² across repeats, and SI Tables S14–S16 also report the sample SD of those ten averages. Response Table R3.3 and SI Table S13 report the ten-repeat mean ± sample SD at each stage endpoint; the table below additionally lists the seed-1 partition ([SI_trajectory.csv](Data/revision/benchmark_summaries/SI_trajectory.csv), included in the ten-repeat mean) for diagnostic reference. MAE is in yield percentage points (pp).

| Stage | Checkpoint | Scheduled | First repeat R² / MAE (pp) | Ten-seed R² ± SD | Ten-seed MAE (pp) ± SD |
|---|---|---:|---:|---:|---:|
| Meta, S14 | 00007 | 120 | 0.747 / 9.09 | 0.721 ± 0.026 | 9.15 ± 0.36 |
| Ortho, S15 | 00013 | 180 | 0.806 / 9.30 | 0.773 ± 0.019 | 9.75 ± 0.44 |
| Para, S16 | 00022 | 270 | 0.757 / 8.89 | 0.733 ± 0.019 | 9.25 ± 0.23 |

Para round 8 (00021) first reached 66% target yield at Table S19 entry 80 (76% combined yield at a 6.6:1 para:ortho ratio). The ten-repeat means were R² = 0.734 and MAE = 9.12 pp at round 8, and R² = 0.733 and MAE = 9.25 pp at the final round 9 checkpoint. Cross-validation evaluates within-space interpolation across the sampled combinatorial condition space.

The [independent classifier](Data/revision/benchmark_summaries/SI_classification.csv) used the same seed-1 folds and an activity threshold strictly above 20%. It classified 229 of 259 records correctly (accuracy 88.42%, F1 0.9133). The regression summary separately reports metrics obtained by thresholding predicted yields.

## Table S12 catalog

[The catalog](notebooks/revision/catalog.csv) fixes the model identifiers, labels, order and group membership. Installing a new fingerprint implementation does not expand the study.

| Group | Count | Notebook and implementation |
|---|---:|---|
| `base` | 2 | [10 · reference encodings](notebooks/Revision_10_representation_benchmarks.ipynb) and [fit.py](notebooks/revision/fit.py). DFT (Ours) uses numerical borane loading in equivalents. All one-hot encodes all components and loading as categories. |
| `skfp` | 7 | [12 · reagent fingerprints](notebooks/Revision_12_skfp_benchmarks.ipynb). This group contains the single Morgan representation, radius 2 and 2,048 bits. |
| `extended` | 27 | [13 · additional fingerprints and descriptors](notebooks/Revision_13_remaining_fingerprints_3D.ipynb). [fingerprints.py](notebooks/revision/fingerprints.py) defines both fingerprint groups and the RDKit conformer workflow. |
| `chemprop` | 1 | [14 · graph model](notebooks/Revision_14_chemprop_benchmarks.ipynb) and [graph.py](notebooks/revision/graph.py). Three independent D-MPNN encoders, depth 3, width 300, 50 epochs. |

The 34 fingerprint or descriptor models and Chemprop encode the borane, initiator and thiol separately. Site, solvent and loading are one-hot in all 35. Encoders are fitted on training rows. [structures.py](notebooks/revision/structures.py) resolves the reagent identities. The first 36 models use CatBoost.

DFT (Ours) achieved R² 0.733 ± 0.019 and MAE 9.25 ± 0.23 pp. All one-hot gave 0.644 ± 0.021 and 10.98 ± 0.23 pp. Morgan gave 0.711 ± 0.019 and 9.79 ± 0.23 pp.

### Data and scoring

- [revision_config.json](notebooks/revision_config.json) fixes the training seed at 0. Notebook 06 uses split seed 1 for each checkpoint. Repeated validation uses split seeds 1 through 10.
- [si_data.py](notebooks/revision/si_data.py) verifies the [SI extract](Data/revision/benchmark_summaries/reference_inputs/SI_backfill_270.csv) before building features. The S19 entry 80 combined yield of 76% and ratio of 6.6:1 give 66% para yield. Conditions without reported results are excluded. [Data/Iteration](Data/Iteration/README.md) archives the stage-by-stage batch workbooks and exclusion masks.
- [summary.py](notebooks/revision/summary.py) verifies split membership, record identifiers, stage and observed yield. It rejects unknown or missing model/snapshot pairs, duplicate rows, incomplete folds and non-finite predictions. [The archive](Data/revision/benchmark_summaries/held_out_predictions.csv.gz) contains 95,830 predictions for S12 and 2,800 for the earlier DFT endpoints, for a total of 98,630 predictions across 1,950 folds. The last row of S13 reuses the first row of S12. The [ablation checks](Data/revision/benchmark_summaries/SI_ablation.csv) cover 400 folds independently.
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
- `python notebooks/benchmark.py fit all --jobs 4` runs all groups and the final audit when all dependencies are available. The `stages` group shares the final DFT folds with `base`. Both training and summarization use the subdirectory of `outputs/revision/SI_37/si_259/refit/folds/` named for the normalized SI input checksum. This prevents reusing a model trained on a different set of target yields. For a new model configuration, start with a new or empty refit directory.
- `summarize` reads only refitted folds and writes `outputs/revision/SI_37/si_259/refit/results/`. It requires all 37 final representations and both earlier DFT endpoints. Archived predictions are never used to fill missing refits.

## Cumulative evaluation and experiment selection

Run `python notebooks/benchmark.py trajectory` to check the [held-out predictions](Data/revision/benchmark_summaries/trajectory_predictions.csv.gz), reproduce the ten-repeat curves and write the per-fold and per-repeat scores to `outputs/revision/SI_37/si_259/trajectory_10seeds/archive/`. Add `--refit --jobs 4` to train all 1,150 folds from scratch in the sibling `refit/` directory. Use `--seed-one` to refit the single-partition comparison in `outputs/revision/SI_37/si_259/trajectory/`. Notebook 06 rebuilds the curves and independently fits the seed-1 comparison in `outputs/revision/reproduction/`.

As detailed in SI §4.2.3 and Table S8, the archived campaign workbooks first include substrate and site identifiers at checkpoint 00006. In the validation pipeline (`si_data.load_si()` and `SI_trajectory.csv`), single-substrate checkpoints 00000–00007 are evaluated with the 44 reaction-condition descriptors—because all 38 substrate/site columns are constant across S1 at checkpoints 00006–00007 (zero variance), omitting or including them yields identical tree splits in CatBoost—and all 82 descriptors enter from checkpoint 00008 onward once S2 joins the dataset.

Direct S3 optimization ranked conditions over the full 205,632-member feasible space by predicted para minus ortho yield plus one standard deviation (`ΔY = Y(1a) − Y(1a′)`). Of 130 scheduled conditions, 121 were tested and 113 yielded numerical values for both isomers; by batch 8, the best para yield reached 26% for direct optimization versus 66% for the hierarchical strategy. Because all direct S3 runs share the same substrate and para reaction site (38 constant site columns), notebook 15b operates directly on the 44 varying condition descriptors.

Notebook 08 reads the cumulative stage datasets and preceding-stage activity masks to evaluate candidate pools for prospective validation (Tables S20–S25), writing low-activity selections to `outputs/revision/Revision_low_activity_*/` and top-ranked candidates to `outputs/revision/Revision_top5_*/`. The compact fingerprint used for MaxMin diversity selection is independent of the 37 representations evaluated in Table S12. All 45 prospective experimental outcomes and predictions are archived in SI Tables S20–S25.

```bash
python notebooks/run_notebooks.py --only reproduction
python notebooks/summarize_s3_multitarget.py
python notebooks/run_notebooks.py Revision_15b_S3_multitarget_corrected_UCB.ipynb
```

To refit the SI §7.1 models, run the following from `notebooks/`. Results are written under `outputs/revision/SI_37/si_259/R4_feature_check/` and `R4_role_check/`.

```bash
python -m revision.features
python -m revision.roles
```
