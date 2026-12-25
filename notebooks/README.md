# Notebook index

Start from the repository root or from this directory. [Revision.md](../Revision.md) maps reviewer comments to the corresponding code, datasets, and tables.

The filenames preserve their numbering so existing links remain stable (numbers 07 and 11 are unused; 15b denotes the direct S3 benchmark). See the [BO workflow guide](BO_REFACTOR.md) for configuration details of the stage-specific optimization notebooks.

Output paths are resolved relative to the repository root. For notebook `00`, set `QC_ROOT` in the first code cell or as an environment variable before launching Jupyter (default: `outputs/dft/`). All other notebooks run directly on the precomputed descriptor caches in `Data/`.

## Main workflow

| Step | Notebook | Purpose |
|---|---|---|
| 00 | [Calculate PhysOrg](00_calculate_physorg.ipynb) | Descriptor provenance. Recalculating quantum-chemical inputs requires external DFT/xTB tools; downstream modeling uses the included descriptor caches. |
| 01–04 | [Meta](01_BO_meta.ipynb), [ortho](02_BO_ortho.ipynb), [para](03_BO_para.ipynb), [transfer](04_BO_transfer.ipynb) | Modular stage-specific Bayesian optimization and transfer workflows powered by [bo_workflow.py](bo_workflow.py). See [BO workflow guide](BO_REFACTOR.md). |
| 05 | [Modelling and validation](05_modelling_validation.ipynb) | Regression and classification validation (seed-1 diagnostic), correlation matrix, and 36-feature CatBoost importance analysis (SI Section 7). |
| 06 | [Checkpoint reproduction](06_reproduce_model_results.ipynb) | Reproduce the ten-repeat five-fold CV curves for Fig. 3b (SI Tables S14–S16) and run the single-partition (seed-1) diagnostic check. |
| 08 | [Stage-end selection](08_Revision_low_activity_selection.ipynb) | Stage-end prospective validation selection: ten low-activity conditions and five highest-ranked untested conditions per stage (SI Tables S20–S25). |
| 09 | [Stage endpoints](Revision_09_stage_seed_robustness.ipynb) | Ten-repeat five-fold cross-validation at each stage endpoint (SI Table S13 and response Table R3.3). |
| 10, 12–14 | [References](Revision_10_representation_benchmarks.ipynb), [fingerprints](Revision_12_skfp_benchmarks.ipynb), [extended descriptors](Revision_13_remaining_fingerprints_3D.ipynb), [Chemprop](Revision_14_chemprop_benchmarks.ipynb) | Benchmark of all 37 reaction representations (SI Table S12 and response Table R3.1). |
| 15b | [Direct S3 optimization](Revision_15b_S3_multitarget_corrected_UCB.ipynb) | Direct multi-objective S3 optimization benchmark using the 44 varying condition descriptors (SI Tables S26–S27 and response Fig. R3.1). |

## Commands from the repository root

```bash
python notebooks/benchmark.py trajectory
python notebooks/benchmark.py archive
python notebooks/run_notebooks.py --only reproduction
python notebooks/run_notebooks.py Revision_15b_S3_multitarget_corrected_UCB.ipynb
```

The benchmark notebooks default to verifying and summarizing the archived held-out predictions. [Refit instructions](../Revision.md#refit-the-models) cover retraining from scratch, optional fingerprint/GPU dependencies, and resuming individual folds.

Use `benchmark.py trajectory` for ten-repeat five-fold cross-validation across all 23 checkpoints (Fig. 3b and SI Tables S14–S16); add `--refit --jobs 4` to retrain all 1,150 folds from scratch or `--seed-one` for the single-partition diagnostic check. The notebook runner executes named notebooks cleanly from top to bottom in fresh kernels. The `--only benchmarks` preset rebuilds Tables S12 and S13, site distributions, and descriptor ablations; the `all` preset additionally executes notebook `06`. See the [dataset specification](../Data/revision/benchmark_summaries/README.md).
