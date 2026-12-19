# Reproducibility audit (19 Dec 2026)

## Verified
- inha_ic50_clean.csv: 390 rows, unique conn/ikey/SMILES, no missing pIC50. Mean 5.857, SD 1.158, range 3.40-8.70, 164 scaffolds, no empty scaffold. Matches the report.
- Tiers A 18 / B 316 / C 56, PAINS 75, one disagreement flag. Matches the report and qc_log.txt.
- IC50_nM and pIC50 are consistent. All 390 conn keys are present in the molecule-level table.
- Benchmark rerun (3 repeats, seed 42): RF Morgan+descriptors MAE 0.562, R2 0.571, Spearman 0.698. SVR Tanimoto MAE 0.572, R2 0.549. Mean baseline MAE 0.980. 191 descriptors kept. Matches the report.

## Data build reproduced
- Ran build_inha_db.py on data/raw/inha_ic50_molecule_level.csv + data/raw/bindingdb_long.csv. The log matches qc_log.txt line for line, and the clean, censored and Ki/Kd outputs match the earlier files exactly (390 / 48 / 51 rows, same values).
- bindingdb_long.csv has 534 rows. The script uses 532; the 2 dropped have no usable structure.
- Not included: BindingDB_All.tsv (too large), and targets.csv for extract_bindingdb.py (target InhA, accession P9WGR1).

## Resolved
- Notebook: replaced by notebooks/InhA_reproduce_cv.ipynb. Executed end to end without errors (test run, 1 repeat).
- Fold-level outputs: inha_cv_full.py saves out-of-fold predictions for every compound, model and repeat (results/predictions/oof_rep*.csv, with fold id and max training similarity), and metrics for each of the 180 model/fold/repeat combinations (results/metrics/fold_metrics_all.csv). Metrics match the earlier run (MAE and R2 differences 0.000), and fold ids match results/predictions/folds_3repeats.csv.
- Uncertainty: the report's "0.562 +/- 0.012" does not match any quantity computed here. Options for the best model: SD across repeats 0.004, SD across the 15 folds 0.063, bootstrap 95% interval 0.514-0.611. The closest number to 0.012 is 0.011, the SD across repeats of RF on Morgan counts only, which may be a row mix-up. This is unverified. The report should quote the bootstrap interval, or state exactly what an SD refers to.

## Open
- Report says seven models. The code runs twelve. The report should list the same set as summary_metrics.csv.
- Compound identity uses the InChIKey connectivity block. 12 of 390 compounds merge different drawings. 8 are the same compound with and without stereochemistry. 4 are real stereoisomer pairs with pIC50 differences of 0.44, 0.10, 0.09 and 0.00. Scaffold folds keep them together, so there is no leakage. A sensitivity run without the 4 pairs has not been done.
- 79 of 390 compounds have at least one undefined stereocentre.
- Descriptor variance filter (std > 1e-8) is computed on all 390 compounds before CV. It uses no labels, but it is not fold-internal.
- Replicate documents for one compound are combined by median across documents. Mention this in the methods.
