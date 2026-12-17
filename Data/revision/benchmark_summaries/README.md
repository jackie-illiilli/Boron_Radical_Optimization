# Retrospective validation using the SI records

Run `python notebooks/benchmark.py archive` from the repository root. It checks the stored predictions against the SI record IDs, labels, sites and fold assignments. The run exports the tables and the row-level files `label_audit_270.csv` and `main_259.csv` under `outputs/revision/SI_38/si_259/archive/`. The [retraining instructions](../../../Revision.md#refit-the-models) use the same input. Neither workflow requires the private Word document or the working analysis folder.

## Data lineage

[SI_backfill_270.csv](reference_inputs/SI_backfill_270.csv) preserves the reported yield text and the original condition identifiers. The source is the 16 December 2026 SI extract (document SHA-256 `5247bd19282ee38314eda8d4353b7bd479e95aba7ab98274e79c5c99de8f0fde`). The four blocks contain 50, 70, 60 and 90 rows. The field `data_row` counts data rows within each table from 1. The field `record_id` follows the 270 scheduled conditions throughout the campaign.

[si_data.py](../../../notebooks/revision/si_data.py) starts with all scheduled rows. For S19, it derives the para target from the combined yield multiplied by the para fraction and rounds half up to whole percentage points. It verifies the resulting targets against `target_rounded_pct`. That field stays blank for trace, limit and unavailable results.

| Population | Meta | Ortho | Para | Total |
|---|---:|---:|---:|---:|
| Scheduled conditions | 120 | 60 | 90 | 270 |
| Main analysis | 111 | 58 | 90 | 259 |

- Eleven scheduled conditions had no reported outcome. Eight used borane 3, one used ether and two used borane 17. Borane 17 could not be synthesized. Records 126 and 129 have no target in the retrospective analysis.
- A separate set of eleven results has a historical numerical code. Four trace results and six below 10% retain 0. One below 5% retains 5. These codes are not exact measurements.
- Relative to the final historical archive, the main analysis restores the DMF identifier for record 39 and the reported yields of records 55, 169 and 170. It removes 126 and 129 and recalculates the para yields of 212 and 216 as 33% and 35%.

## Results

| Analysis | Predictions | Output |
|---|---|---|
| 38 representations and two earlier DFT endpoints | [101,220 predictions](held_out_predictions.csv.gz) | [S12](Table_S12.csv) and [S13](Table_S13.csv) |
| Four feature counts and four component ablations | [20,720 predictions](ablation_predictions.csv.gz) | [Section 7.1](SI_ablation.csv) |
| Site-specific quartiles on 259 rows | Each record contributes once | [Section 6.1](site_distribution.csv) |

All models use split seeds 1 through 10, five folds per seed and training seed 0. Within each analysis, the models share fold assignments. S13 uses cumulative sets of 111, 169 and 259 records and reuses the final DFT row of S12. Ablations are reported separately.

The [frozen final workbook](reference_inputs/Result_sum_00022.xlsx) supplies the historical 257-row fit and the original reagent order for descriptor generation. The [GETAWAY vectors](reference_inputs/GETAWAY_fingerprints.npz) preserve the exact inputs used for the revised results. Historical BO in notebook 06 uses split seed 1 on archived checkpoints of 110, 167 and 257 rows. Its two untested zero codes remain only for historical reproduction. Even when the split seed is 1, the retrospective scores describe a different population.

Run `python notebooks/benchmark.py trajectory` from the repository root to fit the same SI labels in acquisition order at 23 checkpoints using split seed 1. The output is separate from both the historical series and the ten-seed tables.
