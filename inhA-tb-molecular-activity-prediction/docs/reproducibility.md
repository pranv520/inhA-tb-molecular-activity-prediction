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

## Not reproduced yet
- The Colab notebook (InhA_v3) has no saved outputs. Its benchmark cell uses flags (--repeats, --out_dir) that inha_benchmark.py does not accept, and its last cell is a syntax error. It is kept as ORIGINAL and should not be run as is.
- The report's "MAE 0.562 +/- 0.012" does not match this run. The script's MAE_sd is the SD across repeats of the pooled out-of-fold MAE and is 0.004 for this model with 3 repeats. What the 0.012 represents is undetermined.
- Report says seven models. The script runs twelve. The report should list the same set as results.csv.
- The report uses 3 repeats, the same as the run here. The script default is 5; not used.
- Per-fold metrics are not saved. Only pooled per-repeat metrics are, and out-of-fold predictions only for repeat 0.
- Descriptor variance filter (std > 1e-8) is computed on all 390 compounds before CV. It uses no labels, but is a small deviation from fully fold-internal preprocessing.
- 4 of the 12 merged duplicate pairs in the 402-row data had different pIC50 values. The current pipeline takes the median across documents, so this is handled, but it should be stated in the methods.
