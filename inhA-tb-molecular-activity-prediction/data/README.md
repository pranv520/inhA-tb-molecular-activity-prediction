# Data

- raw/inha_ic50_molecule_level.csv: ChEMBL-derived table, one row per molecule (402 rows).
- raw/bindingdb_long.csv: BindingDB extract for InhA, one row per measurement (534 rows: IC50 440, Ki 65, Kd 29). Made by src/extract_bindingdb.py from BindingDB_All.tsv.
- processed/: output of src/build_inha_db.py. The 390-compound file is the one used for modelling.
- metadata/qc_log.txt: log from the curation run. Rebuilding gives an identical log.
- historical/: 402-row first-phase table, kept only to document the earlier pipeline fault. Do not model on it.

Licence and citations: see ../DATA_LICENSE.md.

## Rebuild the processed data
    mkdir build_in && cp data/raw/*.csv build_in/
    python src/build_inha_db.py build_in build_out
build_out/ should match data/processed/ and data/metadata/qc_log.txt.

## Re-extract from BindingDB (optional)
Download BindingDB_All.tsv from bindingdb.org (large file, not in this repo). targets.csv has columns target,uniprot. InhA accession used: P9WGR1.
    python src/extract_bindingdb.py BindingDB_All.tsv targets.csv out_dir
