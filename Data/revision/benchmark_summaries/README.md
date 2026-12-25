# Benchmark summaries and curated experimental dataset

Run `python notebooks/benchmark.py archive` from the repository root. It verifies the held-out predictions against the experimental record IDs, labels, sites, and fold assignments, and exports the summary tables alongside `label_audit_270.csv` and `main_259.csv` under `outputs/revision/SI_37/si_259/archive/`. The [retraining instructions](../../../Revision.md#refit-the-models) use the same input dataset.

## Dataset specification

The archive manifest records `si_input_sha256` from the local `SI_backfill_270.csv`. [The input loader](../../../notebooks/revision/si_data.py) normalizes line endings to LF before verifying the UTF-8 content against `INPUT_DIGEST`.

[SI_backfill_270.csv](reference_inputs/SI_backfill_270.csv) stores the 270 scheduled reaction conditions mapped to SI Tables S10 and S17–S19 (four blocks of 50, 70, 60, and 90 rows). The field `data_row` counts entries within each SI table starting from 1, and `record_id` tracks the 270 scheduled conditions across the campaign.

[si_data.py](../../../notebooks/revision/si_data.py) loads all 270 scheduled rows. For Table S19 (*para* stage), it computes the target product (**1a**) yield as `combined yield × para fraction` (rounded half up to whole percentage points; e.g., entry 80 gives 76% × 6.6 / 7.6 = 66%) and verifies the result against `target_rounded_pct`. That field remains blank for trace, below-limit, and unmeasured entries.

- Eleven scheduled conditions had no reported outcome (eight involving synthetically inaccessible borane 3, two involving unavailable borane 17, and one involving diethyl ether at 120 °C) and are excluded without imputing yields, leaving **259 complete experimental records**. All measured yields of 0% are retained.
- Eleven entries reported as `trace` or below a quantification limit retain consistent numerical codes (`0` for four trace entries and six `<10%` entries; `5` for one `<5%` entry; see SI Section 4.3).

## Results

| Analysis | Predictions | Output |
|---|---|---|
| 37 representations | [95,830 predictions](held_out_predictions.csv.gz) across 1,850 folds | [Table S12](Table_S12.csv) and [unrounded scores](SI_benchmarks.csv) |
| Meta and ortho DFT endpoints | 2,800 additional predictions across 100 folds in the same archive | [Table S13](Table_S13.csv) and [unrounded scores](SI_endpoints.csv) |
| Four feature counts and four component ablations | [20,720 predictions](ablation_predictions.csv.gz) | [SI Section 7.1](SI_ablation.csv) |
| Site-specific quartiles | Each record contributes once | [SI Section 6.1](site_distribution.csv) |

All models use split seeds 1 through 10, five shuffled folds per seed, and CatBoost training seed 0. Within each analysis, all models share identical fold assignments. The final row of Table S13 reuses the DFT result from Table S12. Descriptor ablations are reported separately in SI Section 7.1.

All validation and stage-selection workflows use [the same dataset loader](../../../notebooks/revision/si_data.py). The fingerprint cache retains the reference structure of borane 17 in its original generation order to preserve conformer reproducibility; it contributes no training records. [GETAWAY vectors](reference_inputs/GETAWAY_fingerprints.npz) preserve the reference descriptor vectors for deterministic reproduction.

### Figure 3b and Tables S14–S16

The [cumulative trajectory](SI_trajectory_10seeds.csv) evaluates the 259 complete experimental records scheduled through each of the 23 checkpoints. The experimental yield curve tracks the highest observed target yield within each stage through that round. The R² curve averages five held-out fold scores within each split seed and then averages those ten repeat scores; the reported SD is the sample standard deviation across the ten repeats. MAE follows the same procedure. The [seed-1 series](SI_trajectory.csv) corresponds to the first of the ten repeats.

The [trajectory archive](trajectory_predictions.csv.gz) contains 34,460 held-out predictions spanning 23 checkpoints, 10 split seeds, and 5 folds. CatBoost used 10,000 iterations, depth 2, and training seed 0. Run `python notebooks/benchmark.py trajectory` from the repository root to verify the archived predictions and regenerate the curves, or add `--refit --jobs 4` for a full fresh fit.

At round 0, 26 of the 50 test folds contained only zero yields (two constant test folds also occurred at round 1). Under default scikit-learn settings, imperfect predictions on a constant target receive an R² of 0. All fold scores, including negative R² values from early sparse batches, are retained transparently (SI Section 5.3).

### Classification and interpretation

The [independent activity classifier](SI_classification.csv) uses the same final folds (threshold >20% yield), with [one held-out prediction per record](SI_classification_oof.csv). Notebook `05` fits the exploratory descriptor model on all 259 records and retains 36 non-redundant features (`|r| ≤ 0.90`). The top-37 feature-count ablation in SI Section 7.1 ranks features independently within each training fold.
