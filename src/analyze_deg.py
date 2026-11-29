
"""
Universal Differential Expression Analysis Pipeline.

Loads dataset settings through config_loader.py,
identifies significant DEGs, classifies expression changes,
and preserves statistically significant unannotated genes.
"""

from pathlib import Path
import argparse

import pandas as pd

from src.config_loader import load_config
from src.standardize_data import build_column_mapping, read_deg_file


PROJECT_ROOT = Path(__file__).resolve().parents[1]

DEFAULT_CONFIG_PATH = (
    PROJECT_ROOT / "config" / "datasets" / "GSE159984.json"
)

DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "results" / "deg"

INVALID_ANNOTATIONS = {
    "",
    "character(0)",
    "integer(0)",
    "numeric(0)",
    "nan",
    "none",
    "null",
    "na",
}


def clean_annotation_values(series):
    """Convert invalid annotation placeholders to ordinary NaN."""

    values = series.astype("string").str.strip()

    invalid_mask = values.str.lower().isin(
        INVALID_ANNOTATIONS
    )

    values = values.mask(invalid_mask)

    return values.astype(object).where(
        values.notna(),
        float("nan"),
    )


def load_deg_data(file_path, **options):
    """
    Load raw TSV/TSV.GZ or standardized CSV DEG data.

    Normalize annotation and numerical column types.
    """

    file_path = Path(file_path)

    if not file_path.is_file():
        raise FileNotFoundError(
            f"Input file not found: {file_path}"
        )

    df = read_deg_file(file_path)
    if options:
        from src.standardize_data import prepare_configured_input
        df, _ = prepare_configured_input(df, **options)

    # Share the standardizer's aliases while retaining legacy output names
    # and all input rows (including rows with missing annotations).
    legacy_names = {
        "log2fc": "log2FoldChange",
        "base_mean": "baseMean",
        "gene_symbol": "short_id",
    }
    mapping = build_column_mapping(df.columns)
    df = df.rename(columns={
        source: legacy_names.get(target, target)
        for source, target in mapping.items()
    })

    # Normalize annotation values.
    annotation_columns = [
        "short_id",
        "gene_symbol",
        "ensembl_id",
        "ensembl_id_original",
        "gene_id",
        "description",
        "biotype",
    ]

    for column in annotation_columns:
        if column in df.columns:
            df[column] = clean_annotation_values(
                df[column]
            )

    # Normalize numerical columns.
    numeric_columns = [
        "baseMean",
        "base_mean",
        "log2FoldChange",
        "log2fc",
        "lfcSE",
        "stat",
        "pvalue",
        "padj",
    ]

    for column in numeric_columns:
        if column in df.columns:
            df[column] = pd.to_numeric(
                df[column],
                errors="coerce",
            ).astype("float64")

    # Preserve original Ensembl identifiers.
    if "ensembl_id_original" not in df.columns:

        if "ensembl_id" in df.columns:
            df.insert(
                0,
                "ensembl_id_original",
                df["ensembl_id"].copy(),
            )
        else:
            df.insert(
                0,
                "ensembl_id_original",
                float("nan"),
            )

    return df


def get_log2fc_column(df):
    """Find the available log2 fold-change column."""

    candidates = [
        "log2fc",
        "log2FoldChange",
    ]

    for column in candidates:
        if column in df.columns:
            return column

    raise ValueError(
        "No log2 fold-change column found. "
        "Expected log2fc or log2FoldChange."
    )


def filter_deg(
    df,
    padj_threshold=0.05,
    log2fc_threshold=0.58,
):
    """
    Identify significant, upregulated and downregulated genes.

    Rows without gene annotations are retained.
    """

    if "padj" not in df.columns:
        raise ValueError(
            "Required column missing: padj"
        )

    log2fc_column = get_log2fc_column(df)

    working = df.copy()

    working["padj"] = pd.to_numeric(
        working["padj"],
        errors="coerce",
    )

    working[log2fc_column] = pd.to_numeric(
        working[log2fc_column],
        errors="coerce",
    )

    significant = working[
        (working["padj"] < padj_threshold)
        & (
            working[log2fc_column].abs()
            > log2fc_threshold
        )
    ].copy()

    upregulated = significant[
        significant[log2fc_column] > log2fc_threshold
    ].copy()

    downregulated = significant[
        significant[log2fc_column] < -log2fc_threshold
    ].copy()

    return significant, upregulated, downregulated


def get_unannotated_mask(df):
    """
    Identify rows missing both gene symbol and Ensembl ID.
    """

    symbol_column = next(
        (
            column
            for column in ["short_id", "gene_symbol"]
            if column in df.columns
        ),
        None,
    )

    if symbol_column is None:
        symbol_missing = pd.Series(
            True,
            index=df.index,
        )
    else:
        symbol_missing = clean_annotation_values(
            df[symbol_column]
        ).isna()

    ensembl_column = next(
        (
            column
            for column in [
                "ensembl_id",
                "ensembl_id_original",
            ]
            if column in df.columns
        ),
        None,
    )

    if ensembl_column is None:
        ensembl_missing = pd.Series(
            True,
            index=df.index,
        )
    else:
        ensembl_missing = clean_annotation_values(
            df[ensembl_column]
        ).isna()

    return symbol_missing & ensembl_missing


def analyze_dataset(
    dataset_name,
    input_dir=None,
    output_dir=DEFAULT_OUTPUT_DIR,
    padj_threshold=0.05,
    log2fc_threshold=0.58,
    input_filename=None,
    input_options=None,
):
    """Analyze one dataset and save DEG results."""

    print(f"\n[ANALYSIS] {dataset_name}")

    if input_filename is None:
        raise ValueError(
            f"Input filename must be provided for {dataset_name}."
        )

    input_filename = Path(input_filename)

    if input_filename.is_absolute():
        input_path = input_filename
    else:
        if input_dir is None:
            raise ValueError(
                "input_dir is required for relative input filenames."
            )

        input_path = Path(input_dir) / input_filename

    df = load_deg_data(input_path, **(input_options or {}))

    significant, upregulated, downregulated = filter_deg(
        df,
        padj_threshold,
        log2fc_threshold,
    )

    # Keep the standardized DEG outputs consistent with the standardized
    # input tables used by enrichment_analysis.py and the consistency tests.
    # Rows without both a gene symbol and an Ensembl ID are preserved
    # separately in the unannotated output file below.
    significant_unannotated_mask = get_unannotated_mask(significant)
    unannotated_deg = significant.loc[
        significant_unannotated_mask
    ].copy()
    annotated_significant = significant.loc[
        ~significant_unannotated_mask
    ].copy()

    upregulated_unannotated_mask = get_unannotated_mask(upregulated)
    annotated_upregulated = upregulated.loc[
        ~upregulated_unannotated_mask
    ].copy()

    downregulated_unannotated_mask = get_unannotated_mask(downregulated)
    annotated_downregulated = downregulated.loc[
        ~downregulated_unannotated_mask
    ].copy()

    output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    # Save flat DEG files for visualization and backward compatibility.
    significant.to_csv(
        output_dir / f"{dataset_name}_all_deg.csv",
        index=False,
    )

    upregulated.to_csv(
        output_dir / f"{dataset_name}_upregulated.csv",
        index=False,
    )

    downregulated.to_csv(
        output_dir / f"{dataset_name}_downregulated.csv",
        index=False,
    )




    # Save each dataset's DEG results in its own directory.
    # This structure is shared by enrichment_analysis.py and its tests:
    # results/deg/<dataset_name>/{all_deg,upregulated,downregulated}.csv
    dataset_output_dir = output_dir / dataset_name
    dataset_output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    annotated_significant.to_csv(
        dataset_output_dir / "all_deg.csv",
        index=False,
    )

    annotated_upregulated.to_csv(
        dataset_output_dir / "upregulated.csv",
        index=False,
    )

    annotated_downregulated.to_csv(
        dataset_output_dir / "downregulated.csv",
        index=False,
    )

    # Preserve significant but unannotated genes separately.

    unannotated_dir = output_dir / "unannotated"

    unannotated_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    unannotated_deg.to_csv(
        unannotated_dir
        / f"{dataset_name}_unannotated_deg.csv",
        index=False,
    )

    annotated_deg_count = len(annotated_significant)

    summary = {
        "dataset": dataset_name,
        "total_genes": len(df),
        "significant_deg": len(significant),
        "upregulated": len(upregulated),
        "downregulated": len(downregulated),
        "annotated_significant_deg": annotated_deg_count,
        "unannotated_significant_deg": len(unannotated_deg),
    }

    print(f"Total genes: {len(df):,}")
    print(f"Significant DEGs: {len(significant):,}")
    print(f"Upregulated: {len(upregulated):,}")
    print(f"Downregulated: {len(downregulated):,}")
    print(f"Annotated DEGs: {annotated_deg_count:,}")
    print(f"Unannotated DEGs: {len(unannotated_deg):,}")

    return summary


def load_analysis_config(config_path=None):
    """
    Backward-compatible wrapper.

    All actual configuration loading and validation
    are delegated to config_loader.py.
    """

    settings = load_config(
        config_path or DEFAULT_CONFIG_PATH
    )

    return {
        "padj_threshold": settings["analysis"]["padj_threshold"],
        "log2fc_threshold": settings["analysis"]["log2fc_threshold"],
        "datasets": list(settings["input"]["files"]),
        "input_dir": settings["input"]["directory"],
        "input_files": {
            name: item["filename"]
            for name, item in settings["input"]["files"].items()
        },
        "output_dir": settings["output"]["directory"],
        "settings": settings,
    }


def analyze_all_datasets(
    config_path=None,
    output_dir=None,
):
    """Run DEG analysis across all datasets in the JSON config."""

    settings = load_config(
        config_path or DEFAULT_CONFIG_PATH
    )

    input_config = settings["input"]
    analysis_config = settings["analysis"]

    # Use JSON output directory unless explicitly overridden.
    if output_dir is None:
        output_dir = settings["output"]["directory"]

    output_dir = Path(output_dir)

    summaries = []

    from src.standardize_data import input_options
    for dataset_name, file_info in input_config["files"].items():

        summary = analyze_dataset(
            dataset_name=dataset_name,
            input_filename=file_info["path"],
            input_options=input_options(input_config),
            output_dir=output_dir,
            padj_threshold=analysis_config["padj_threshold"],
            log2fc_threshold=analysis_config["log2fc_threshold"],
        )

        summaries.append(summary)

    summary_df = pd.DataFrame(summaries)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    summary_path = output_dir / "deg_summary.csv"

    summary_df.to_csv(
        summary_path,
        index=False,
    )

    print("\n[COMPLETE] DEG analysis finished.")
    print(f"Dataset: {settings['dataset']['accession']}")
    print(f"Datasets analyzed: {len(summaries)}")
    print(f"Summary saved: {summary_path}")

    return summary_df


def main():
    parser = argparse.ArgumentParser(
        description="Universal GEO DEG analysis pipeline"
    )

    parser.add_argument(
        "--config",
        default=str(DEFAULT_CONFIG_PATH),
        help="Path to dataset configuration JSON",
    )

    parser.add_argument(
        "--output",
        default=None,
        help="Optional output directory override",
    )

    args = parser.parse_args()

    analyze_all_datasets(
        config_path=args.config,
        output_dir=args.output,
    )


if __name__ == "__main__":
    main()
