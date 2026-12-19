# InhA IC50 prediction: scaffold-grouped QSAR benchmark

Predicts pIC50 against M. tuberculosis InhA from molecular structure. Part of a minor project on AI-assisted molecule prioritisation for MDR/XDR-TB. Scope is InhA enzyme inhibition only. It does not predict whole-cell anti-TB activity, MDR/XDR strain efficacy, safety or clinical suitability.

## Status
- Dataset: 390 unique compounds, 164 Murcko scaffolds, exact IC50 only (data/processed/inha_ic50_clean.csv).
- Benchmark: 12 models, scaffold-grouped 5-fold CV repeated 3 times (the design in the report). Results in results/metrics/cv_results_3repeats.csv.
- Result is moderate and preliminary. Best models: RF on Morgan counts + RDKit descriptors (MAE 0.562, R2 0.571, Spearman 0.698) vs mean baseline (MAE 0.980).
- The data build reproduces exactly from data/raw (see data/README.md and docs/reproducibility.md).

## Layout
- data/raw: ChEMBL-derived molecule-level table (input to curation)
- data/processed: curated exact-IC50 set (390), censored IC50 (48), Ki/Kd (separate endpoint)
- data/metadata: qc_log.txt from the curation run
- data/historical: first-phase 402-row table, kept for audit only. Do not model on it.
- src: extract_bindingdb.py (BindingDB extract), build_inha_db.py (curation), inha_benchmark.py (CV benchmark)
- results: metrics, frozen folds, out-of-fold predictions, figure
- docs: reproducibility notes, data dictionary

## Run
    pip install -r requirements.txt
    python src/inha_benchmark.py data/processed/inha_ic50_clean.csv results_run 3
Runtime is about 4.5 minutes for 3 repeats on one CPU. Outputs: folds.csv, results.csv, oof_predictions.csv, pred_vs_true.png.

## Data sources
ChEMBL (EMBL-EBI) and BindingDB. Data licence and citations: DATA_LICENSE.md. Code licence: MIT (LICENSE).
