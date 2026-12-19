# Data dictionary

## data/processed/inha_ic50_clean.csv (390 rows, one per InChIKey connectivity block)
- conn: first 14 characters of the InChIKey. Compound identity key used for dedup and joins.
- ikey: full InChIKey of the standardised structure.
- std_smiles: SMILES after largest-fragment selection and neutralisation.
- chembl_ids: ChEMBL molecule IDs, ';'-separated. Empty for 5 compounds.
- pIC50: regression label. 9 - log10(IC50 in nM).
- IC50_nM: IC50 in nM, derived from pIC50.
- n_docs: number of source documents behind the value.
- range_log: max - min of per-document pIC50 (log units).
- documents: PMIDs or DOIs, ';'-separated. Empty for the 55 ChEMBL-aggregate-only compounds.
- source: bindingdb+chembl (335) or chembl_aggregate_only (55).
- tier: A = 2+ documents, B = 1 document, C = aggregate-only or documents disagree by more than 1 log unit.
- flag_doc_disagree: True if range_log > 1 (1 compound).
- pains: True if the compound matches an RDKit PAINS filter (75 compounds).
- active_pIC50_ge6: 1 if pIC50 >= 6.

## data/processed/inha_ic50_censored.csv (48 rows)
Compounds with only censored IC50 ('>' or '<'). Not used for regression.
- relation, bound_pIC50, n, pmid, label (inactive_below_bound or unclear).

## data/processed/inha_ki_kd_separate.csv (51 rows)
Ki/Kd values, kept separate from IC50. Columns: conn, endpoint (KI/KD), std_smiles, ikey, pActivity, n, also_has_ic50.

## data/raw/inha_ic50_molecule_level.csv (402 rows)
ChEMBL-derived, molecule-level. Columns: inchikey, canonical_smiles, molecule_chembl_id, n_measurements, n_documents, nM_geomean, log_range, pIC50, conflict_gt2log.

## results/
- folds_3repeats.csv: fold (0-4) per compound per repeat (rep0..rep2), keyed by conn.
- oof_predictions_repeat0.csv: out-of-fold predictions from repeat 0, one column per model.
- cv_results_3repeats.csv: mean and SD across repeats of pooled out-of-fold metrics.
