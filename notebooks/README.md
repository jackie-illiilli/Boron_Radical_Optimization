# Notebook index

Start in the repository root or in this directory. [Revision.md](../Revision.md) maps reviewer comments to the relevant code, data and tables.

Output paths are shown relative to the repository root. For notebook 00, set `QC_ROOT` in the first code cell or as an environment variable before starting Jupyter. It defaults to `outputs/dft/`. Relative values resolve from the repository root. An external calculation directory can be supplied through the environment without saving a local path in the notebook. The other notebooks use the cached descriptors in `Data/`.

## Main workflow

| Step | Notebook | Purpose |
|---|---|---|
| 00 | [Calculate PhysOrg](00_calculate_physorg.ipynb) | Descriptor provenance. Recalculating the quantum-chemical inputs requires external tools and local configuration. The models can use the included caches. |
| 01–04 | [Meta](01_BO_meta.ipynb), [ortho](02_BO_ortho.ipynb), [para](03_BO_para.ipynb), [transfer](04_BO_transfer.ipynb) | Independent Bayesian optimization runs using [bo_workflow.py](bo_workflow.py). See [BO settings](BO_REFACTOR.md). |
| 05 | [Modelling and validation](05_modelling_validation.ipynb) | Final regression and classification, correlations and feature importance. |
| 06 | [Historical reproduction](06_reproduce_model_results.ipynb) | Refit the historical series using split seed 1 (257 final records). |
| 08 | [Stage-end selection](08_Revision_low_activity_selection.ipynb) | Low, intermediate and high predicted yields. |
| 09 | [Stage endpoints](Revision_09_stage_seed_robustness.ipynb) | Ten split seeds at SI endpoints of 111, 169 and 259 records, Table S13. |
| 10, 12–14 | [References](Revision_10_representation_benchmarks.ipynb), [fingerprints](Revision_12_skfp_benchmarks.ipynb), [extended descriptors](Revision_13_remaining_fingerprints_3D.ipynb), [Chemprop](Revision_14_chemprop_benchmarks.ipynb) | The 38 representations in Table S12 on 259 SI records. |
| 15b | [Direct S3 optimization](Revision_15b_S3_multitarget_corrected_UCB.ipynb) | Replay batch eight with 44 descriptors. Rounds 1–4 also used 38 constant site descriptors. |

## Commands from the repository root

```bash
python notebooks/benchmark.py archive
python notebooks/benchmark.py trajectory
python notebooks/run_notebooks.py --only reproduction
python notebooks/run_notebooks.py Revision_15b_S3_multitarget_corrected_UCB.ipynb
```

The benchmark notebooks default to recalculating results from archived held-out predictions. [Refit instructions](../Revision.md#refit-the-models) cover the optional fingerprint and GPU dependencies, resuming individual folds and combining results.

Use `benchmark.py trajectory` for the 23 cumulative SI fits with split seed 1 (259 final records). The notebook runner executes named notebooks in fresh kernels and saves their outputs on success. The `--only benchmarks` preset rebuilds Tables S12 and S13, site distributions and retrospective ablations. The `all` preset also runs the historical reproduction in notebook 06. See the [SI data guide](../Data/revision/benchmark_summaries/README.md).
