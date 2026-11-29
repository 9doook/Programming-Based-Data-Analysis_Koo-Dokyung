"""
Universal functional enrichment analysis for GEO transcriptome datasets.

Features
--------
1. Loads dataset and enrichment settings from JSON configuration.
2. Uses standardized DEG tables and dataset-specific DEG result folders.
3. Performs hypergeometric over-representation analysis.
4. Applies Benjamini-Hochberg multiple-testing correction.
5. Caches Enrichr gene-set libraries with SHA-256 verification.
6. Saves enrichment tables, summaries, and gene-mapping reports.
"""

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

from src.config_loader import PROJECT_ROOT, load_config
from src.analyze_deg import load_deg_data


# ============================================================
# 1. Default configuration and compatibility settings
# ============================================================

DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "datasets" / "GSE159984.json"

GENE_GROUPS = {
    "all": "all_deg",
    "upregulated": "upregulated",
    "downregulated": "downregulated",
}

RESULT_COLUMNS = [
    "term",
    "overlap_count",
    "term_size",
    "query_size",
    "background_size",
    "gene_ratio",
    "fold_enrichment",
    "pvalue",
    "adjusted_pvalue",
    "genes",
]


def _load_default_settings():
    """Load the default dataset configuration for module-level compatibility."""
    return load_config(DEFAULT_CONFIG_PATH)


_DEFAULT_SETTINGS = _load_default_settings()

DEFAULT_DATASETS = list(_DEFAULT_SETTINGS["input"]["files"])

# These constants remain available for existing tests and scripts.
DATA_FILES = {
    name: PROJECT_ROOT / "results" / "standardized" / f"{name}.csv"
    for name in DEFAULT_DATASETS
}

DEG_DIR = Path(_DEFAULT_SETTINGS["output"]["directory"])
ENRICHMENT_DIR = DEG_DIR.parent / "enrichment"
LIBRARY_DIR = PROJECT_ROOT / "data" / "gene_sets"

ENRICHMENT_FDR = _DEFAULT_SETTINGS["enrichment"]["fdr_threshold"]
GENE_SET_LIBRARIES = dict(
    _DEFAULT_SETTINGS["enrichment"]["gene_set_libraries"]
)


# ============================================================
# 2. Configuration helpers
# ============================================================

def get_dataset_paths(config):
    """Build standardized input paths and DEG output paths from config."""
    output_dir = Path(config["output"]["directory"])
    standardized_dir = output_dir.parent / "standardized"
    deg_dir = output_dir

    standardized_files = {
        dataset: standardized_dir / f"{dataset}.csv"
        for dataset in config["input"]["files"]
    }

    return standardized_files, deg_dir


def configure_analysis(config_path=None):
    """Load a configuration and return all paths and analysis settings."""
    selected_config = config_path or DEFAULT_CONFIG_PATH
    config = load_config(selected_config)

    standardized_files, deg_dir = get_dataset_paths(config)
    enrichment_dir = deg_dir.parent / "enrichment"

    return {
        "config": config,
        "data_files": standardized_files,
        "deg_dir": deg_dir,
        "enrichment_dir": enrichment_dir,
        "fdr_threshold": config["enrichment"]["fdr_threshold"],
        "gene_set_libraries": dict(
            config["enrichment"]["gene_set_libraries"]
        ),
    }


# ============================================================
# 3. Gene identifier normalization
# ============================================================

def normalize_gene_symbols(values):
    """Remove missing values and duplicates and normalize gene symbols."""
    symbols = set()

    invalid_symbols = {
        "",
        "NAN",
        "NONE",
        "NA",
        "CHARACTER(0)",
        "INTEGER(0)",
        "NUMERIC(0)",
    }

    for value in values:
        if pd.isna(value):
            continue

        symbol = str(value).strip().upper()

        if symbol not in invalid_symbols:
            symbols.add(symbol)

    return symbols


def get_gene_symbols(df):
    """Extract gene symbols from a standardized or original DEG dataframe."""
    if "gene_symbol" in df.columns:
        column = "gene_symbol"
    elif "short_id" in df.columns:
        column = "short_id"
    else:
        raise ValueError(
            "gene_symbol 또는 short_id 열이 존재하지 않습니다."
        )

    return normalize_gene_symbols(df[column])


# ============================================================
# 4. Gene-set library management
# ============================================================

def load_gene_set_library(library_name, organism="Human"):
    """Download a gene-set library or reuse a checksum-verified local cache."""
    LIBRARY_DIR.mkdir(parents=True, exist_ok=True)

    library_path = LIBRARY_DIR / f"{library_name}.json"
    metadata_path = LIBRARY_DIR / f"{library_name}_metadata.json"

    if library_path.exists():
        print(f"[CACHE] {library_name}")

        if not metadata_path.exists():
            raise ValueError(
                f"라이브러리 메타데이터가 없습니다: {metadata_path}"
            )

        with metadata_path.open(encoding="utf-8") as file:
            metadata = json.load(file)

        checksum = hashlib.sha256(
            library_path.read_bytes()
        ).hexdigest()

        if checksum != metadata.get("sha256"):
            raise ValueError(
                f"라이브러리 체크섬 불일치: {library_name}"
            )

        with library_path.open(encoding="utf-8") as file:
            raw_library = json.load(file)

    else:
        print(f"[DOWNLOAD] {library_name}")

        downloaded = gp.get_library(
            name=library_name,
            organism=organism,
        )

        raw_library = {}

        for term, genes in downloaded.items():
            normalized = normalize_gene_symbols(genes)

            if normalized:
                raw_library[term] = sorted(normalized)

        if not raw_library:
            raise ValueError(f"빈 라이브러리: {library_name}")

        with library_path.open("w", encoding="utf-8") as file:
            json.dump(
                raw_library,
                file,
                ensure_ascii=False,
                indent=2,
                sort_keys=True,
            )

        checksum = hashlib.sha256(
            library_path.read_bytes()
        ).hexdigest()

        metadata = {
            "library_name": library_name,
            "source": "Enrichr",
            "organism": organism,
            "downloaded_at_utc": datetime.now(
                timezone.utc
            ).isoformat(),
            "gseapy_version": gp.__version__,
            "term_count": len(raw_library),
            "sha256": checksum,
        }

        with metadata_path.open("w", encoding="utf-8") as file:
            json.dump(
                metadata,
                file,
                ensure_ascii=False,
                indent=2,
            )

    library = {
        term: normalize_gene_symbols(genes)
        for term, genes in raw_library.items()
    }

    library = {
        term: genes
        for term, genes in library.items()
        if genes
    }

    if not library:
        raise ValueError(
            f"사용 가능한 유전자 집합이 없습니다: {library_name}"
        )

    print(f"유전자 집합 수: {len(library):,}")
    return library


# ============================================================
# 5. Hypergeometric over-representation analysis
# ============================================================

def run_enrichment(
    query_genes,
    background_genes,
    gene_sets,
    fdr_threshold=ENRICHMENT_FDR,
):
    """Perform hypergeometric enrichment and BH multiple-testing correction."""
    query_genes = set(query_genes)
    background_genes = set(background_genes)

    library_genes = set()
    for genes in gene_sets.values():
        library_genes.update(genes)

    effective_background = background_genes & library_genes
    effective_query = query_genes & effective_background

    background_size = len(effective_background)
    query_size = len(effective_query)

    mapping_report = {
        "input_query_genes": len(query_genes),
        "input_background_genes": len(background_genes),
        "mapped_query_genes": query_size,
        "mapped_background_genes": background_size,
        "unmapped_query_genes": len(query_genes - effective_query),
        "unmapped_background_genes": len(
            background_genes - effective_background
        ),
        "query_outside_background": len(
            query_genes - background_genes
        ),
        "unmapped_query_symbols": sorted(
            query_genes - effective_query
        ),
        "tested_terms": 0,
        "significant_terms": 0,
    }

    if background_size == 0 or query_size == 0:
        return pd.DataFrame(columns=RESULT_COLUMNS), mapping_report

    results = []

    for term, genes in gene_sets.items():
        term_genes = set(genes) & effective_background
        term_size = len(term_genes)

        if term_size == 0:
            continue

        overlap = effective_query & term_genes
        overlap_count = len(overlap)

        pvalue = float(
            hypergeom.sf(
                overlap_count - 1,
                background_size,
                term_size,
                query_size,
            )
        )

        gene_ratio = overlap_count / query_size
        expected_ratio = term_size / background_size
        fold_enrichment = gene_ratio / expected_ratio

        results.append({
            "term": term,
            "overlap_count": overlap_count,
            "term_size": term_size,
            "query_size": query_size,
            "background_size": background_size,
            "gene_ratio": gene_ratio,
            "fold_enrichment": fold_enrichment,
            "pvalue": pvalue,
            "genes": ";".join(sorted(overlap)),
        })

    if not results:
        return pd.DataFrame(columns=RESULT_COLUMNS), mapping_report

    result_df = pd.DataFrame(results)

    result_df["adjusted_pvalue"] = false_discovery_control(
        result_df["pvalue"].to_numpy(),
        method="bh",
    )

    result_df = result_df[RESULT_COLUMNS]

    result_df = result_df.sort_values(
        by=["adjusted_pvalue", "pvalue", "term"],
        ascending=True,
    ).reset_index(drop=True)

    mapping_report["tested_terms"] = len(result_df)
    mapping_report["significant_terms"] = int(
        (result_df["adjusted_pvalue"] < fdr_threshold).sum()
    )

    return result_df, mapping_report


# ============================================================
# 6. Dataset-level enrichment analysis
# ============================================================

def _read_standardized_data(file_path):
    """Load a standardized DEG table and validate required columns."""
    file_path = Path(file_path)

    if not file_path.exists():
        raise FileNotFoundError(
            f"표준화된 입력 파일을 찾을 수 없습니다: {file_path}"
        )

    df = pd.read_csv(file_path)

    required = {"gene_symbol", "log2fc", "padj"}
    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"표준화된 파일에 필수 열이 없습니다: {sorted(missing)}"
        )

    for column in ("log2fc", "padj"):
        df[column] = pd.to_numeric(df[column], errors="coerce")

    return df


def _resolve_deg_result_path(deg_dir, dataset_name, filename):
    """
    Find a DEG result file in either supported output layout.

    Current analyze_deg.py layout:
        results/deg/<dataset>_<group>.csv

    Legacy nested layout:
        results/deg/<dataset>/<group>.csv

    The current flat layout is checked first because it is the layout
    generated by the current analyze_deg.py implementation.
    """
    deg_dir = Path(deg_dir)
    filename = str(filename)

    if not filename.lower().endswith(".csv"):
        filename += ".csv"

    candidates = [
        deg_dir / f"{dataset_name}_{filename}",
        deg_dir / dataset_name / filename,
    ]

    for candidate in candidates:
        if candidate.is_file():
            return candidate

    checked_paths = "\\n".join(f"  - {path}" for path in candidates)
    raise FileNotFoundError(
        f"DEG 결과 파일을 찾을 수 없습니다: {dataset_name}/{filename}\\n"
        f"확인한 경로:\\n{checked_paths}"
    )


def analyze_dataset(
    dataset_name,
    file_path=None,
    libraries=None,
    deg_dir=None,
    enrichment_dir=None,
    fdr_threshold=ENRICHMENT_FDR,
    library_names=None,
):
    """Run enrichment for all, upregulated, and downregulated genes."""
    print(f"\n[ANALYSIS] {dataset_name}")

    file_path = Path(
        file_path or DATA_FILES[dataset_name]
    )
    deg_dir = Path(deg_dir or DEG_DIR)
    enrichment_dir = Path(enrichment_dir or ENRICHMENT_DIR)

    full_df = _read_standardized_data(file_path)

    valid = (
        np.isfinite(full_df["log2fc"])
        & np.isfinite(full_df["padj"])
        & full_df["padj"].between(0, 1)
    )

    background_df = full_df.loc[valid]
    background_genes = get_gene_symbols(background_df)

    print(f"배경 데이터 행 수: {len(background_df):,}")
    print(f"고유 배경 유전자 기호 수: {len(background_genes):,}")

    dataset_dir = enrichment_dir / dataset_name
    dataset_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    mapping_reports = []

    for group_name, filename in GENE_GROUPS.items():
        deg_path = _resolve_deg_result_path(
            deg_dir=deg_dir,
            dataset_name=dataset_name,
            filename=filename,
        )

        deg_df = pd.read_csv(deg_path)
        query_genes = get_gene_symbols(deg_df)

        print(f"\n[GROUP] {group_name}")
        print(f"DEG 행 수: {len(deg_df):,}")
        print(f"고유 DEG 유전자 기호 수: {len(query_genes):,}")

        for library_key, gene_sets in libraries.items():
            result_df, mapping = run_enrichment(
                query_genes,
                background_genes,
                gene_sets,
                fdr_threshold=fdr_threshold,
            )

            significant = result_df.loc[
                result_df["adjusted_pvalue"] < fdr_threshold
            ].copy()

            all_path = (
                dataset_dir / f"{group_name}_{library_key}_all.csv"
            )
            significant_path = (
                dataset_dir
                / f"{group_name}_{library_key}_significant.csv"
            )

            result_df.to_csv(
                all_path,
                index=False,
                encoding="utf-8-sig",
            )
            significant.to_csv(
                significant_path,
                index=False,
                encoding="utf-8-sig",
            )

            mapping.update({
                "dataset": dataset_name,
                "gene_group": group_name,
                "library": library_key,
                "library_name": (library_names or {}).get(
                    library_key, library_key
                ),
                "fdr_threshold": fdr_threshold,
                "deg_rows": len(deg_df),
                "background_rows": len(background_df),
            })
            mapping_reports.append(mapping)

            summary_rows.append({
                "dataset": dataset_name,
                "gene_group": group_name,
                "library": library_key,
                "library_name": (library_names or {}).get(
                    library_key, library_key
                ),
                "fdr_threshold": fdr_threshold,
                "deg_rows": len(deg_df),
                "unique_query_symbols": len(query_genes),
                "mapped_query_genes": mapping["mapped_query_genes"],
                "mapped_background_genes": mapping[
                    "mapped_background_genes"
                ],
                "tested_terms": mapping["tested_terms"],
                "significant_terms": len(significant),
            })

            print(
                f"[RESULT] {library_key}: "
                f"매핑 유전자 {mapping['mapped_query_genes']:,}개, "
                f"검정 경로 {mapping['tested_terms']:,}개, "
                f"유의한 경로 {len(significant):,}개"
            )

    return summary_rows, mapping_reports


# ============================================================
# 7. Full pipeline
# ============================================================

def main(config_path=None):
    """Run enrichment using the selected JSON dataset configuration."""
    settings = configure_analysis(config_path)

    config = settings["config"]
    data_files = settings["data_files"]
    deg_dir = settings["deg_dir"]
    enrichment_dir = settings["enrichment_dir"]
    fdr_threshold = settings["fdr_threshold"]
    library_names = settings["gene_set_libraries"]

    organism = config["dataset"]["organism"]

    print("[START] Functional enrichment analysis")
    print(f"Dataset: {config['dataset']['accession']}")
    print(f"Organism: {organism}")
    print(f"FDR threshold: {fdr_threshold}")
    print(f"Datasets: {len(data_files)}")
    print(f"Libraries: {len(library_names)}")

    enrichment_dir.mkdir(parents=True, exist_ok=True)

    libraries = {
        key: load_gene_set_library(name, organism=organism)
        for key, name in library_names.items()
    }

    all_summary_rows = []
    all_mapping_reports = []

    for dataset_name, file_path in data_files.items():
        summary_rows, mapping_reports = analyze_dataset(
            dataset_name=dataset_name,
            file_path=file_path,
            libraries=libraries,
            deg_dir=deg_dir,
            enrichment_dir=enrichment_dir,
            fdr_threshold=fdr_threshold,
            library_names=library_names,
        )

        all_summary_rows.extend(summary_rows)
        all_mapping_reports.extend(mapping_reports)

    summary_df = pd.DataFrame(all_summary_rows)

    summary_path = enrichment_dir / "enrichment_summary.csv"
    summary_df.to_csv(
        summary_path,
        index=False,
        encoding="utf-8-sig",
    )

    mapping_path = enrichment_dir / "gene_mapping_report.json"
    with mapping_path.open("w", encoding="utf-8") as file:
        json.dump(
            all_mapping_reports,
            file,
            ensure_ascii=False,
            indent=2,
        )

    print("\n[COMPLETE] Enrichment analysis finished.")
    print(f"전체 분석 조합 수: {len(summary_df):,}")
    print(f"분석 요약: {summary_path}")
    print(f"유전자 매핑 보고서: {mapping_path}")
    print(f"결과 저장 경로: {enrichment_dir}")

    return summary_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Universal GEO functional enrichment analysis"
    )
    parser.add_argument(
        "--config",
        default=str(DEFAULT_CONFIG_PATH),
        help="Path to dataset configuration JSON",
    )
    args = parser.parse_args()

    main(args.config)
