# Hierarchical optimization: experimental rounds and files

Use the CSV for the conditions proposed **in a round** and the Excel workbook for the experimental records available **after that round**. The five-digit suffix is a global checkpoint ID. Stage-specific round numbers restart at 1 for meta, ortho and para. These files cover the original hierarchical campaign on S1, S2 and S3. The separate direct S3 comparator is in [Data/revision/S3_multitarget](../revision/S3_multitarget/).

For example, ortho round 1 starts from the meta endpoint, [Result_sum_00007.xlsx](Result_sum_00007.xlsx). Its ten proposed conditions are in [data_00008.csv](data_00008.csv). The resulting cumulative workbook, [Result_sum_00008.xlsx](Result_sum_00008.xlsx), has 130 records, of which 119 are complete.

## File roles

- **Batch sheets** — `first_Data.csv` lists the initial 50 diversity-selected conditions. Each subsequent `data_NNNNN.csv` lists ten recommendations, with reagent identities/SMILES, solvent and borane loading (`eqs`). Headers vary across historical batches. See the [curated dataset extract](../revision/benchmark_summaries/reference_inputs/SI_backfill_270.csv) for the reported yields mapped to SI Tables S10 and S17–S19.
- **Selection order** — Start with the 50 rows of `first_Data.csv` and append the ten rows of each batch sheet in checkpoint order. Match conditions by borane, thiol, initiator, solvent and loading within each stage. Candidate positions depend on the order and size of the enumerated library.
- **Cumulative measurements** — `Result_sum_NNNNN.xlsx` contains all recorded attempts through that checkpoint. Its `yield` column is target-product yield in percent. Use one snapshot at a time. Measured zeros are valid yields.
- **Stage filters** — [drop_n.pkl](drop_n.pkl) flags positions excluded before the ortho stage. [drop_p.pkl](drop_p.pkl) is cumulative and includes those earlier exclusions before the para stage. Both have 222,768 entries in nominal candidate order. The first stores integer flags (cast to Boolean for masking), the second Boolean flags. Within the 205,632 feasible conditions the first excludes 2,751 and the second excludes 15,600 in total, leaving 190,032. Apply each mask on its original index before intersecting with the feasible set.

See [Historical exclusion masks](drop_masks.md) for the original grid order, the difference between 12,932 and 12,849 additional exclusions, and a reproducible count check.

## Round-by-round lookup

| ID | Stage and round | Batch sheet | Cumulative measurements | New conditions |
|---|---|---|---|---:|
| 00000 | Initial design (S1) | [first_Data.csv](first_Data.csv) | [Result_sum_00000.xlsx](Result_sum_00000.xlsx) | 50 |
| 00001 | Meta 1 (S1) | [data_00001.csv](data_00001.csv) | [Result_sum_00001.xlsx](Result_sum_00001.xlsx) | 10 |
| 00002 | Meta 2 (S1) | [data_00002.csv](data_00002.csv) | [Result_sum_00002.xlsx](Result_sum_00002.xlsx) | 10 |
| 00003 | Meta 3 (S1) | [data_00003.csv](data_00003.csv) | [Result_sum_00003.xlsx](Result_sum_00003.xlsx) | 10 |
| 00004 | Meta 4 (S1) | [data_00004.csv](data_00004.csv) | [Result_sum_00004.xlsx](Result_sum_00004.xlsx) | 10 |
| 00005 | Meta 5 (S1) | [data_00005.csv](data_00005.csv) | [Result_sum_00005.xlsx](Result_sum_00005.xlsx) | 10 |
| 00006 | Meta 6 (S1) | [data_00006.csv](data_00006.csv) | [Result_sum_00006.xlsx](Result_sum_00006.xlsx) | 10 |
| 00007 | Meta 7 (S1) | [data_00007.csv](data_00007.csv) | [Result_sum_00007.xlsx](Result_sum_00007.xlsx) | 10 |
| 00008 | Ortho 1 (S2) | [data_00008.csv](data_00008.csv) | [Result_sum_00008.xlsx](Result_sum_00008.xlsx) | 10 |
| 00009 | Ortho 2 (S2) | [data_00009.csv](data_00009.csv) | [Result_sum_00009.xlsx](Result_sum_00009.xlsx) | 10 |
| 00010 | Ortho 3 (S2) | [data_00010.csv](data_00010.csv) | [Result_sum_00010.xlsx](Result_sum_00010.xlsx) | 10 |
| 00011 | Ortho 4 (S2) | [data_00011.csv](data_00011.csv) | [Result_sum_00011.xlsx](Result_sum_00011.xlsx) | 10 |
| 00012 | Ortho 5 (S2) | [data_00012.csv](data_00012.csv) | [Result_sum_00012.xlsx](Result_sum_00012.xlsx) | 10 |
| 00013 | Ortho 6 (S2) | [data_00013.csv](data_00013.csv) | [Result_sum_00013.xlsx](Result_sum_00013.xlsx) | 10 |
| 00014 | Para 1 (S3) | [data_00014.csv](data_00014.csv) | [Result_sum_00014.xlsx](Result_sum_00014.xlsx) | 10 |
| 00015 | Para 2 (S3) | [data_00015.csv](data_00015.csv) | [Result_sum_00015.xlsx](Result_sum_00015.xlsx) | 10 |
| 00016 | Para 3 (S3) | [data_00016.csv](data_00016.csv) | [Result_sum_00016.xlsx](Result_sum_00016.xlsx) | 10 |
| 00017 | Para 4 (S3) | [data_00017.csv](data_00017.csv) | [Result_sum_00017.xlsx](Result_sum_00017.xlsx) | 10 |
| 00018 | Para 5 (S3) | [data_00018.csv](data_00018.csv) | [Result_sum_00018.xlsx](Result_sum_00018.xlsx) | 10 |
| 00019 | Para 6 (S3) | [data_00019.csv](data_00019.csv) | [Result_sum_00019.xlsx](Result_sum_00019.xlsx) | 10 |
| 00020 | Para 7 (S3) | [data_00020.csv](data_00020.csv) | [Result_sum_00020.xlsx](Result_sum_00020.xlsx) | 10 |
| 00021 | Para 8 (S3) | [data_00021.csv](data_00021.csv) | [Result_sum_00021.xlsx](Result_sum_00021.xlsx) | 10 |
| 00022 | Para 9 (S3) | [data_00022.csv](data_00022.csv) | [Result_sum_00022.xlsx](Result_sum_00022.xlsx) | 10 |

The stage endpoints are 00007, 00013 and 00022. Para round 8 (00021) is the penultimate checkpoint. The final workbook comprises 50 initial conditions plus 7 meta, 6 ortho and 9 para batches of ten.

See the [dataset specification](../revision/benchmark_summaries/README.md) for yield coding and exclusions.

**Workbook archive.** These files archive the stage-by-stage batch sheets, cumulative workbooks, and activity masks from the hierarchical campaign. For model training and cross-validation, use the [curated dataset loader](../../notebooks/revision/si_data.py), which loads the 270 scheduled conditions and excludes the 11 entries without reported outcomes.
