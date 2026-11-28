
import pandas as pd
from pathlib import Path

files = {
    "t2d": "GSE159984_de-t2d.tsv.gz",
    "combined_stress": "GSE159984_de-d4pg.tsv.gz",
    "palmitate": "GSE159984_de-d4p.tsv.gz",
    "glucose": "GSE159984_de-d4g.tsv.gz",
}

def is_missing_annotation(series):
    values = series.astype("string").str.strip().str.lower()

    invalid_values = [
        "",
        "character(0)",
        "integer(0)",
        "numeric(0)",
        "nan",
        "none",
        "null",
        "na",
    ]

    return values.isna() | values.isin(invalid_values)


for name, filename in files.items():

    path = Path("data/raw") / filename
    df = pd.read_csv(path, sep="\t")

    # Missing annotation detection
    missing_symbol = is_missing_annotation(df["short_id"])
    missing_ensembl = is_missing_annotation(df["ensembl_id"])

    # Rows without both identifiers
    unannotated = missing_symbol & missing_ensembl

    # DEG criteria
    padj = pd.to_numeric(df["padj"], errors="coerce")
    log2fc = pd.to_numeric(
        df["log2FoldChange"],
        errors="coerce"
    )

    significant = (
        (padj < 0.05)
        & (log2fc.abs() > 0.58)
    )

    print("\n" + "=" * 45)
    print(f"DATASET: {name}")
    print("=" * 45)

    print(f"Total rows: {len(df):,}")
    print(f"Missing gene symbols: {missing_symbol.sum():,}")
    print(f"Missing Ensembl IDs: {missing_ensembl.sum():,}")
    print(f"Completely unannotated: {unannotated.sum():,}")

    print(
        "Significant DEG among unannotated rows:",
        int((unannotated & significant).sum())
    )

    print(
        "Total significant DEGs:",
        int(significant.sum())
    )

print("\n[COMPLETE] Missing annotation check finished.")
