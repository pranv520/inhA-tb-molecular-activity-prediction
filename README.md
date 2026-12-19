# InhA IC50 prediction: scaffold-grouped QSAR benchmark

Predicts pIC50 against M. tuberculosis InhA from molecular structure. Part of a minor project on AI-assisted molecule prioritisation for MDR/XDR-TB. Scope is InhA enzyme inhibition only. It does not predict whole-cell anti-TB activity, MDR/XDR strain efficacy, safety or clinical suitability.

## Status
- Dataset: 390 unique compounds, 164 Murcko scaffolds, exact IC50 only (data/processed/inha_ic50_clean.csv). Built from 402 ChEMBL-derived rows and 534 BindingDB rows; 2 BindingDB rows have no usable structure, so the curation log reports 532.
- Benchmark: 12 models, scaffold-grouped 5-fold CV repeated 3 times. Full outputs: results/metrics/summary_metrics.csv, fold_metrics_all.csv and results/predictions/oof_rep{0,1,2}.csv.
- Best model: RF on Morgan counts + RDKit descriptors. MAE 0.562 (95% bootstrap interval 0.514-0.611; SD across the 15 folds 0.063; SD across repeats 0.004), R2 0.571, Spearman 0.698. Mean baseline MAE 0.980.
- The interval is the honest uncertainty. The SD across repeats is small because every repeat uses the same 390 molecules.
- Preliminary result on a small dataset. It supports ranking compounds within the chemistry seen here; it does not show the model works on new scaffolds beyond that.
- The data build reproduces exactly from data/raw (see data/README.md and docs/reproducibility.md).

## Layout
- data/raw: ChEMBL-derived molecule-level table (input to curation)
- data/processed: curated exact-IC50 set (390), censored IC50 (48), Ki/Kd (separate endpoint)
- data/metadata: qc_log.txt from the curation run
- data/historical: first-phase 402-row table, kept for audit only. Do not model on it.
- src: extract_bindingdb.py (BindingDB extract), build_inha_db.py (curation), inha_benchmark.py (CV functions and original summary run), inha_cv_full.py (CV with all outputs saved)
- results: per-fold and per-repeat metrics, frozen folds, out-of-fold predictions for all repeats, figure
- notebooks: InhA_reproduce_cv.ipynb (runs the scripts; Colab-ready)
- docs: reproducibility notes, data dictionary

## Run
    pip install -r requirements.txt
    python src/inha_cv_full.py run data/processed/inha_ic50_clean.csv results_run 0 1 2
    python src/inha_cv_full.py summarise data/processed/inha_ic50_clean.csv results_run
Each repeat takes about 90 seconds on one CPU. Or open notebooks/InhA_reproduce_cv.ipynb in Colab.

## Data sources
ChEMBL (EMBL-EBI) and BindingDB. Data licence and citations: DATA_LICENSE.md. Code licence: MIT (LICENSE).
