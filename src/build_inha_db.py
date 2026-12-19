#!/usr/bin/env python3
"""
Build the InhA v1 database from:
  - inha_ic50_molecule_level.csv  (your ChEMBL-derived, molecule-level table)
  - bindingdb_long.csv            (output of extract_bindingdb.py)

Usage: python build_inha_db.py <dir_with_inputs> <out_dir>

Rules (each one is logged to qc_log.txt):
  1. Standardise structures (largest fragment, neutralise) and identify compounds by the
     InChIKey connectivity block (first 14 chars). This merges stereo/tautomer/E-Z drawings
     of the same compound, which would otherwise leak across train/test folds.
  2. Remove corrupted records: measurements with no PMID from DOI 10.1007/s00044-010-9518-8.
     Their value in nM equals 10^(pIC50) of the correct measurement for the same compound
     (a double unit conversion), and a PMID-backed record exists for every one of them.
  3. One value per document (PMID, else DOI): geometric mean within a document, then
     MEDIAN across documents. Compounds whose documents disagree by >1 log unit are flagged.
  4. Compounds present only in the ChEMBL-derived table (no BindingDB IC50 row) keep that
     table's value and are tiered 'C' (single aggregate, not re-verifiable here).
  5. Censored IC50 ('>' values) go to a separate classification file, never into regression.
  6. Ki / Kd are kept in a separate file; they are not mixed into the IC50 label.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

RDLogger.DisableLog("rdApp.*")
BAD_DOI = "10.1007/s00044-010-9518-8"

_lf = rdMolStandardize.LargestFragmentChooser()
_un = rdMolStandardize.Uncharger()


def standardise(smi):
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if m is None:
        return None, None
    m = _un.uncharge(_lf.choose(m))
    try:
        return Chem.MolToSmiles(m), inchi.MolToInchiKey(m)
    except Exception:
        return None, None


def pv(nm):
    return 9.0 - np.log10(nm)


def main(inp, out):
    inp, out = Path(inp), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    log = []

    base = pd.read_csv(inp / "inha_ic50_molecule_level.csv")
    bdb = pd.read_csv(inp / "bindingdb_long.csv")

    for df, col in ((base, "canonical_smiles"), (bdb, "smiles")):
        r = df[col].map(standardise)
        df["std_smiles"] = [x[0] for x in r]
        df["ikey"] = [x[1] for x in r]
        df["conn"] = df["ikey"].str[:14]
    base = base.dropna(subset=["conn"])
    bdb = bdb.dropna(subset=["conn"])
    log.append(f"ChEMBL-derived rows: {len(base)}  unique compounds (connectivity): {base.conn.nunique()}")
    log.append(f"BindingDB rows: {len(bdb)}")

    # ---- exact IC50 measurements -------------------------------------------------
    ex = bdb[(bdb.endpoint == "IC50") & (bdb.relation == "=")].copy()
    ex["pIC50_meas"] = pv(ex.value_nM)
    bad = (ex.PMID.isna()) & (ex["Article DOI"] == BAD_DOI)
    has_sibling = ex.conn.isin(set(ex[~bad & ex.PMID.notna()].conn))
    drop = bad & has_sibling
    log.append(f"Corrupted records removed (no PMID, DOI {BAD_DOI}): {int(drop.sum())} rows, "
               f"{ex[drop].conn.nunique()} compounds")
    ex = ex[~drop].copy()
    ex["doc"] = ex.PMID.astype("Int64").astype(str).where(ex.PMID.notna(), ex["Article DOI"].fillna("nodoc"))

    per_doc = (ex.groupby(["conn", "doc"], as_index=False)
                 .agg(p=("pIC50_meas", "mean")))  # mean of pIC50 == log-geometric mean
    agg = (per_doc.groupby("conn")
                  .agg(pIC50=("p", "median"), n_docs=("doc", "nunique"),
                       range_log=("p", lambda s: s.max() - s.min()))
                  .reset_index())
    docs = ex.groupby("conn").doc.apply(lambda s: ";".join(sorted(set(s)))).rename("documents")
    agg = agg.merge(docs, on="conn")
    agg["source"] = "bindingdb+chembl"

    # ---- compounds only in the ChEMBL-derived table -------------------------------
    b1 = base.drop_duplicates("conn")
    only = b1[~b1.conn.isin(set(agg.conn))].copy()
    only_df = pd.DataFrame({
        "conn": only.conn, "pIC50": only.pIC50, "n_docs": only.n_documents,
        "range_log": only.log_range, "documents": "", "source": "chembl_aggregate_only"})
    log.append(f"Compounds only in ChEMBL-derived table: {len(only_df)}")
    allc = pd.concat([agg, only_df], ignore_index=True)

    # representative structure + ids
    rep = pd.concat([
        base[["conn", "std_smiles", "ikey", "molecule_chembl_id"]],
        bdb[["conn", "std_smiles", "ikey"]].assign(molecule_chembl_id=np.nan)
    ]).drop_duplicates("conn")
    ids = base.groupby("conn").molecule_chembl_id.apply(
        lambda s: ";".join(sorted(set(s.dropna())))).rename("chembl_ids")
    allc = allc.merge(rep[["conn", "std_smiles", "ikey"]], on="conn", how="left").merge(ids, on="conn", how="left")

    # ---- flags / tiers --------------------------------------------------------
    p = FilterCatalogParams()
    p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    fc = FilterCatalog(p)
    allc["pains"] = [fc.HasMatch(Chem.MolFromSmiles(s)) for s in allc.std_smiles]
    allc["flag_doc_disagree"] = allc.range_log.fillna(0) > 1.0
    tier = np.where(allc.source == "chembl_aggregate_only", "C",
            np.where(allc.flag_doc_disagree, "C",
            np.where(allc.n_docs >= 2, "A", "B")))
    allc["tier"] = tier
    allc["IC50_nM"] = (10 ** (9 - allc.pIC50)).round(3)
    allc["active_pIC50_ge6"] = (allc.pIC50 >= 6).astype(int)
    cols = ["conn", "ikey", "std_smiles", "chembl_ids", "pIC50", "IC50_nM", "n_docs", "range_log",
            "documents", "source", "tier", "flag_doc_disagree", "pains", "active_pIC50_ge6"]
    allc = allc[cols].sort_values("pIC50", ascending=False)
    allc.to_csv(out / "inha_ic50_clean.csv", index=False)
    log.append(f"FINAL exact-IC50 compounds: {len(allc)}  tiers: {allc.tier.value_counts().to_dict()}")
    log.append(f"pIC50 spike check - compounds within 4.5±0.01: {int(((allc.pIC50-4.5).abs()<0.01).sum())}")
    log.append(f"PAINS-flagged: {int(allc.pains.sum())}")

    # ---- censored ----------------------------------------------------------------
    cen = bdb[(bdb.endpoint == "IC50") & (bdb.relation.isin([">", "<"]))].copy()
    cen = cen[~cen.conn.isin(set(allc.conn))]
    cen["bound_pIC50"] = pv(cen.value_nM)
    cen = (cen.groupby(["conn", "relation"], as_index=False)
              .agg(std_smiles=("std_smiles", "first"), ikey=("ikey", "first"),
                   bound_pIC50=("bound_pIC50", "median"), n=("value_nM", "size"),
                   pmid=("PMID", "first")))
    cen["label"] = np.where((cen.relation == ">") & (cen.bound_pIC50 <= 5.0), "inactive_below_bound", "unclear")
    cen.to_csv(out / "inha_ic50_censored.csv", index=False)
    log.append(f"Censored-only compounds (new vs exact set): {len(cen)}; "
               f"label counts: {cen.label.value_counts().to_dict()}")

    # ---- Ki / Kd --------------------------------------------------------------------
    kk = bdb[bdb.endpoint.isin(["KI", "KD"]) & (bdb.relation == "=")].copy()
    kk["pActivity"] = pv(kk.value_nM)
    kk = (kk.groupby(["conn", "endpoint"], as_index=False)
            .agg(std_smiles=("std_smiles", "first"), ikey=("ikey", "first"),
                 pActivity=("pActivity", "median"), n=("value_nM", "size")))
    kk["also_has_ic50"] = kk.conn.isin(set(allc.conn))
    kk.to_csv(out / "inha_ki_kd_separate.csv", index=False)
    log.append(f"Ki/Kd compounds: {kk.conn.nunique()}; of which not in IC50 set: "
               f"{kk[~kk.also_has_ic50].conn.nunique()}")

    (out / "qc_log.txt").write_text("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
