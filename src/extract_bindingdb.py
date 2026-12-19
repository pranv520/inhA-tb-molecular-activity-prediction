#!/usr/bin/env python3
"""
Extract per-target activity data from BindingDB_All.tsv, keyed on UniProt accession.

Why this exists: BindingDB lists the protein in up to 50 "chains", with SwissProt
(reviewed) and TrEMBL (unreviewed) accessions in SEPARATE columns. A script that looks
at only one column misses targets. Several Mtb proteins (e.g. Pks13 I6X8D2, Rv0678
I6Y8F7) are TrEMBL entries.

Usage:
    python extract_bindingdb.py BindingDB_All.tsv targets.csv out_dir

targets.csv needs columns: target,uniprot   (add more accessions with ';' e.g. P9WGR1;P9WGR0)
"""
import re
import sys
import pandas as pd
from pathlib import Path

CHUNK = 200_000
MAX_CHAINS = 50


def find_cols(header):
    """Map the columns we need, by case-insensitive pattern, from the real header."""
    low = {h.lower(): h for h in header}

    def pick(*cands):
        for c in cands:
            if c.lower() in low:
                return low[c.lower()]
        return None

    cols = {
        "smiles": pick("Ligand SMILES"),
        "inchikey": pick("Ligand InChI Key"),
        "ic50": pick("IC50 (nM)"),
        "ki": pick("Ki (nM)"),
        "kd": pick("Kd (nM)"),
        "ec50": pick("EC50 (nM)"),
        "target_name": pick("Target Name"),
        "organism": pick("Target Source Organism According to Curator or DataSource"),
        "pmid": pick("PMID"),
        "doi": pick("Article DOI"),
        "source": pick("Curation/DataSource"),
        "nchains": pick("Number of Protein Chains in Target (>1 implies a multichain complex)"),
        "assay_ph": pick("pH"),
        "assay_temp": pick("Temp (C)"),
    }
    chain_cols = []  # (chain_no, swissprot_col, trembl_col)
    for i in range(1, MAX_CHAINS + 1):
        sp = pick(f"UniProt (SwissProt) Primary ID of Target Chain {i}")
        tr = pick(f"UniProt (TrEMBL) Primary ID of Target Chain {i}")
        if sp or tr:
            chain_cols.append((i, sp, tr))
    return cols, chain_cols


VAL = re.compile(r"^\s*([<>]=?|~)?\s*([0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\s*$")


def parse_value(x):
    """'>10000' -> ('>', 10000.0); '12.5' -> ('=', 12.5); junk -> (None, None)."""
    if pd.isna(x):
        return None, None
    m = VAL.match(str(x))
    if not m:
        return None, None
    rel = m.group(1) or "="
    rel = {"~": "="}.get(rel, rel)
    return rel, float(m.group(2))


def main(tsv, targets_csv, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(targets_csv)
    acc2target = {}
    for _, r in t.iterrows():
        for a in str(r["uniprot"]).split(";"):
            acc2target[a.strip()] = r["target"]
    accs = set(acc2target)

    header = pd.read_csv(tsv, sep="\t", nrows=0, dtype=str).columns.tolist()
    cols, chain_cols = find_cols(header)
    missing = [k for k in ("smiles", "inchikey", "ic50", "ki", "kd") if cols[k] is None]
    if missing:
        sys.exit(f"Required columns not found in header: {missing}")
    if not chain_cols:
        sys.exit("No UniProt chain columns found; check the file/header.")
    print("columns mapped:", {k: v for k, v in cols.items() if v})
    print(f"UniProt chain column pairs found: {len(chain_cols)}")

    usecols = {v for v in cols.values() if v}
    for _, sp, tr in chain_cols:
        usecols |= {c for c in (sp, tr) if c}

    hits = []
    for chunk in pd.read_csv(tsv, sep="\t", usecols=list(usecols), dtype=str,
                             chunksize=CHUNK, low_memory=False, on_bad_lines="skip"):
        matched_acc = pd.Series([None] * len(chunk), index=chunk.index, dtype=object)
        matched_chain = pd.Series([None] * len(chunk), index=chunk.index, dtype=object)
        for i, sp, tr in chain_cols:
            for c in (sp, tr):
                if not c:
                    continue
                m = chunk[c].isin(accs) & matched_acc.isna()
                matched_acc[m] = chunk.loc[m, c]
                matched_chain[m] = i
        sel = matched_acc.notna()
        if sel.any():
            sub = chunk[sel].copy()
            sub["matched_accession"] = matched_acc[sel]
            sub["matched_chain"] = matched_chain[sel]
            hits.append(sub)

    if not hits:
        sys.exit("No rows matched any accession. Check targets.csv accession spelling.")
    df = pd.concat(hits, ignore_index=True)
    df["target"] = df["matched_accession"].map(acc2target)

    # long format: one row per (measurement, endpoint)
    rows = []
    for ep in ("ic50", "ki", "kd", "ec50"):
        c = cols.get(ep)
        if not c:
            continue
        sub = df[df[c].notna()].copy()
        parsed = sub[c].map(parse_value)
        sub["relation"] = [p[0] for p in parsed]
        sub["value_nM"] = [p[1] for p in parsed]
        sub["endpoint"] = ep.upper()
        sub = sub[sub["value_nM"].notna() & (sub["value_nM"] > 0)]
        rows.append(sub)
    long = pd.concat(rows, ignore_index=True)

    keep = ["target", "matched_accession", "matched_chain", "endpoint", "relation", "value_nM",
            cols["inchikey"], cols["smiles"], cols.get("organism"), cols.get("target_name"),
            cols.get("nchains"), cols.get("pmid"), cols.get("doi"), cols.get("source")]
    keep = [k for k in keep if k]
    long = long[keep].rename(columns={cols["inchikey"]: "inchikey", cols["smiles"]: "smiles"})
    long["inchikey_conn"] = long["inchikey"].str[:14]
    long.to_csv(out / "bindingdb_long.csv", index=False)

    # summary
    summ = (long.assign(exact=long["relation"].eq("="))
                .groupby(["target", "endpoint"])
                .agg(rows=("value_nM", "size"),
                     unique_compounds=("inchikey_conn", "nunique"),
                     exact_rows=("exact", "sum"))
                .reset_index())
    summ.to_csv(out / "bindingdb_summary.csv", index=False)
    print(summ.to_string(index=False))
    if cols.get("source"):
        print("\nData sources (BindingDB re-imports ChEMBL; dedupe against your ChEMBL pull!):")
        print(long[cols["source"]].value_counts().head(10).to_string())


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
