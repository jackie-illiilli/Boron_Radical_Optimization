# Hierarchical optimization: experimental rounds and files

Use the CSV for the conditions proposed **in a round** and the Excel workbook for the experimental records available **after that round**. The five-digit suffix is a global checkpoint ID. Stage-specific round numbers restart at 1 for meta, ortho and para. These files cover the original hierarchical campaign on S1, S2 and S3. The separate direct S3 comparator is in [Data/revision/S3_multitarget](../revision/S3_multitarget/).

For example, ortho round 1 starts from the meta endpoint, [Result_sum_00007.xlsx](Result_sum_00007.xlsx). Its ten proposed conditions are in [data_00008.csv](data_00008.csv). The resulting cumulative workbook, [Result_sum_00008.xlsx](Result_sum_00008.xlsx), has 130 records, of which 120 are complete.

## File roles

- **Batch sheets** — `first_Data.csv` lists the initial 50 diversity-selected conditions. Each subsequent `data_NNNNN.csv` lists ten recommendations, with reagent identities/SMILES, solvent and borane loading (`eqs`). Headers vary across historical batches. Use the workbooks to replay historical labels. See the [SI table extract](../revision/benchmark_summaries/reference_inputs/SI_backfill_270.csv) for reported yields.
- **Selection indices** — Each `picker_NNNNN.npy` is a cumulative one-dimensional array of zero-based positions in the original candidate enumeration. The initial array has 50 entries. Every subsequent array appends ten entries to its predecessor. For a single later batch, use the final ten. These indices depend on historical candidate order. Match records by chemical identifiers when comparing to a rebuilt space.
- **Cumulative measurements** — `Result_sum_NNNNN.xlsx` contains all recorded attempts through that checkpoint. Its `yield` column is target-product yield in percent. Use one snapshot at a time. Earlier records can be corrected in a later workbook. The complete-row counts below refer to the archived validation run at each checkpoint. Measured zeros are valid yields.
- **Stage filters** — [drop_n.pkl](drop_n.pkl) flags positions excluded before the ortho stage. [drop_p.pkl](drop_p.pkl) is cumulative and includes those earlier exclusions before the para stage. Both have 222,768 entries in nominal candidate order. The first stores integer flags (cast to Boolean for masking), the second Boolean flags. Within the 205,632 feasible conditions the first excludes 2,751 and the second excludes 15,600 in total, leaving 190,032. Apply each mask on its original index before intersecting with the feasible set.

See [Historical exclusion masks](drop_masks.md) for the original grid order, the difference between 12,932 and 12,849 additional exclusions, and a reproducible count check.

## Round-by-round lookup

| ID | Stage and round | Batch sheet | Selection indices through round | Cumulative measurements | New conditions | Cumulative records | Complete rows |
|---|---|---|---|---|---:|---:|---:|
| 00000 | Initial design (S1) | [first_Data.csv](first_Data.csv) | [picker_00000.npy](picker_00000.npy) | [Result_sum_00000.xlsx](Result_sum_00000.xlsx) | 50 | 50 | 42 |
| 00001 | Meta 1 (S1) | [data_00001.csv](data_00001.csv) | [picker_00001.npy](picker_00001.npy) | [Result_sum_00001.xlsx](Result_sum_00001.xlsx) | 10 | 60 | 51 |
| 00002 | Meta 2 (S1) | [data_00002.csv](data_00002.csv) | [picker_00002.npy](picker_00002.npy) | [Result_sum_00002.xlsx](Result_sum_00002.xlsx) | 10 | 70 | 61 |
| 00003 | Meta 3 (S1) | [data_00003.csv](data_00003.csv) | [picker_00003.npy](picker_00003.npy) | [Result_sum_00003.xlsx](Result_sum_00003.xlsx) | 10 | 80 | 70 |
| 00004 | Meta 4 (S1) | [data_00004.csv](data_00004.csv) | [picker_00004.npy](picker_00004.npy) | [Result_sum_00004.xlsx](Result_sum_00004.xlsx) | 10 | 90 | 80 |
| 00005 | Meta 5 (S1) | [data_00005.csv](data_00005.csv) | [picker_00005.npy](picker_00005.npy) | [Result_sum_00005.xlsx](Result_sum_00005.xlsx) | 10 | 100 | 90 |
| 00006 | Meta 6 (S1) | [data_00006.csv](data_00006.csv) | [picker_00006.npy](picker_00006.npy) | [Result_sum_00006.xlsx](Result_sum_00006.xlsx) | 10 | 110 | 100 |
| 00007 | Meta 7 (S1) | [data_00007.csv](data_00007.csv) | [picker_00007.npy](picker_00007.npy) | [Result_sum_00007.xlsx](Result_sum_00007.xlsx) | 10 | 120 | 110 |
| 00008 | Ortho 1 (S2) | [data_00008.csv](data_00008.csv) | [picker_00008.npy](picker_00008.npy) | [Result_sum_00008.xlsx](Result_sum_00008.xlsx) | 10 | 130 | 120 |
| 00009 | Ortho 2 (S2) | [data_00009.csv](data_00009.csv) | [picker_00009.npy](picker_00009.npy) | [Result_sum_00009.xlsx](Result_sum_00009.xlsx) | 10 | 140 | 130 |
| 00010 | Ortho 3 (S2) | [data_00010.csv](data_00010.csv) | [picker_00010.npy](picker_00010.npy) | [Result_sum_00010.xlsx](Result_sum_00010.xlsx) | 10 | 150 | 140 |
| 00011 | Ortho 4 (S2) | [data_00011.csv](data_00011.csv) | [picker_00011.npy](picker_00011.npy) | [Result_sum_00011.xlsx](Result_sum_00011.xlsx) | 10 | 160 | 150 |
| 00012 | Ortho 5 (S2) | [data_00012.csv](data_00012.csv) | [picker_00012.npy](picker_00012.npy) | [Result_sum_00012.xlsx](Result_sum_00012.xlsx) | 10 | 170 | 157 |
| 00013 | Ortho 6 (S2) | [data_00013.csv](data_00013.csv) | [picker_00013.npy](picker_00013.npy) | [Result_sum_00013.xlsx](Result_sum_00013.xlsx) | 10 | 180 | 167 |
| 00014 | Para 1 (S3) | [data_00014.csv](data_00014.csv) | [picker_00014.npy](picker_00014.npy) | [Result_sum_00014.xlsx](Result_sum_00014.xlsx) | 10 | 190 | 177 |
| 00015 | Para 2 (S3) | [data_00015.csv](data_00015.csv) | [picker_00015.npy](picker_00015.npy) | [Result_sum_00015.xlsx](Result_sum_00015.xlsx) | 10 | 200 | 187 |
| 00016 | Para 3 (S3) | [data_00016.csv](data_00016.csv) | [picker_00016.npy](picker_00016.npy) | [Result_sum_00016.xlsx](Result_sum_00016.xlsx) | 10 | 210 | 197 |
| 00017 | Para 4 (S3) | [data_00017.csv](data_00017.csv) | [picker_00017.npy](picker_00017.npy) | [Result_sum_00017.xlsx](Result_sum_00017.xlsx) | 10 | 220 | 207 |
| 00018 | Para 5 (S3) | [data_00018.csv](data_00018.csv) | [picker_00018.npy](picker_00018.npy) | [Result_sum_00018.xlsx](Result_sum_00018.xlsx) | 10 | 230 | 217 |
| 00019 | Para 6 (S3) | [data_00019.csv](data_00019.csv) | [picker_00019.npy](picker_00019.npy) | [Result_sum_00019.xlsx](Result_sum_00019.xlsx) | 10 | 240 | 227 |
| 00020 | Para 7 (S3) | [data_00020.csv](data_00020.csv) | [picker_00020.npy](picker_00020.npy) | [Result_sum_00020.xlsx](Result_sum_00020.xlsx) | 10 | 250 | 237 |
| 00021 | Para 8 (S3) | [data_00021.csv](data_00021.csv) | [picker_00021.npy](picker_00021.npy) | [Result_sum_00021.xlsx](Result_sum_00021.xlsx) | 10 | 260 | 247 |
| 00022 | Para 9 (S3) | [data_00022.csv](data_00022.csv) | [picker_00022.npy](picker_00022.npy) | [Result_sum_00022.xlsx](Result_sum_00022.xlsx) | 10 | 270 | 257 |

The stage endpoints are 00007, 00013 and 00022. Para round 8 (00021) is the penultimate checkpoint. The final workbook comprises 50 initial conditions plus 7 meta, 6 ortho and 9 para batches of ten. The final archive has 257 complete rows. Twelve rows lacked a yield and one lacked a solvent identifier. From ortho round 1, records 126 and 129 carry zero codes for untested borane 17 conditions. From ortho round 5, the archive lacks the solvent identifier for record 39. The meta endpoint had 110 rows, whereas the final archive contains 109 meta rows.

The [retrospective validation](../revision/benchmark_summaries/README.md) reconciles these entries with the SI. It uses 111, 169 and 259 records at the cumulative endpoints. The historical counts above apply to Fig. 3b and Tables S14–S16.

**Workbook provenance.** The counts above refer to the modelling snapshots. The current final workbook includes a later entry and has 258 complete rows. The validation code uses the [archived final workbook](../revision/benchmark_summaries/reference_inputs/Result_sum_00022.xlsx) (257 complete rows) and checks the file hash. Snapshots 00000–00021 in this directory have the same complete records as the originals. For byte-level checks against historical training manifests, use Git commit `0f58c00655b7d969a37c3ff1ae6afbfe00a7497f`.
