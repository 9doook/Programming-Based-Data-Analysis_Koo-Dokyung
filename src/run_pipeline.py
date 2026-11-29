"""
One-command GEO transcriptomic analysis pipeline.

Run from the project root:
    python -m src.run_pipeline --config config/datasets/GSE159984.json

The runner prepares missing input files, validates and standardizes them,
then runs DEG analysis, visualizations, enrichment analysis, and enrichment
visualizations in the required order.
"""
from __future__ import annotations

import argparse
import gzip
import json
import time
import zlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

from src.config_loader import PROJECT_ROOT, load_config
from src.download_data import (
    calculate_sha256,
    download_file,
    save_manifest,
    validate_gzip,
)
from src.standardize_data import (
    read_deg_file,
    input_options,
    prepare_configured_input,
    split_annotation_rows,
    standardize_deg_file,
)
from src.validate_data import inspect_file
from src.analyze_deg import analyze_all_datasets
from src.visualize_deg import main as visualize_deg
from src.enrichment_analysis import main as run_enrichment
from src.visualize_enrichment import main as visualize_enrichment


def _now_utc() -> str:
    return datetime.now(timezone.utc).isoformat()


def _write_report(path: Path, report: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = path.with_suffix(path.suffix + ".tmp")
    try:
        temporary_path.write_text(
            json.dumps(report, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        temporary_path.replace(path)
    finally:
        if temporary_path.exists():
            temporary_path.unlink()


def _ensure_input_files(settings: dict) -> list[dict]:
    """Reuse valid local inputs and download only missing/corrupt files."""
    input_config = settings["input"]
    base_url = input_config.get("base_url")
    records = []

    for label, file_info in input_config["files"].items():
        file_path = Path(file_info["path"])
        filename = file_info["filename"]
        record = {
            "label": label,
            "filename": filename,
            "path": str(file_path),
        }

        valid_existing = file_path.is_file() and file_path.stat().st_size > 0
        if valid_existing and file_path.suffix.lower() == ".gz":
            try:
                validate_gzip(file_path)
            except (OSError, EOFError, gzip.BadGzipFile, zlib.error):
                print(f"[REPAIR] 손상된 입력 파일을 다시 다운로드합니다: {filename}")
                file_path.unlink(missing_ok=True)
                valid_existing = False

        if valid_existing:
            record.update({
                "status": "cached",
                "size_bytes": file_path.stat().st_size,
                "sha256": calculate_sha256(file_path),
                "url": f"{base_url}{filename}" if base_url else None,
            })
            print(f"[CACHE] {label}: {filename}")
        else:
            if not base_url:
                raise ValueError(
                    f"입력 파일이 없고 input.base_url도 설정되지 않았습니다: {file_path}"
                )
            url = f"{base_url.rstrip('/')}/{filename}"
            print(f"[DOWNLOAD] {label}: {filename}")
            downloaded = download_file(url, file_path)
            record.update(downloaded)
            record["status"] = "downloaded"

        records.append(record)

    manifest_path = Path(input_config["directory"]) / "download_manifest.json"
    if not manifest_path.is_absolute():
        manifest_path = PROJECT_ROOT / manifest_path
    save_manifest(records, manifest_path)
    print(f"[MANIFEST] {manifest_path}")
    return records


def _run_quality_control(settings: dict) -> list[dict]:
    """Run detailed GSE159984 QC or schema-based QC for other GEO tables."""
    reports = []
    accession = settings["dataset"]["accession"]

    for label, file_info in settings["input"]["files"].items():
        file_path = Path(file_info["path"])
        print(f"\n[QC] {label}: {file_path.name}")

        if accession == "GSE159984":
            report = inspect_file(label, file_path)
        else:
            raw = read_deg_file(file_path)
            options = input_options(settings["input"])
            prepared, excluded = prepare_configured_input(raw, **options)
            annotated, unannotated = split_annotation_rows(prepared, options.get("duplicate_symbol_policy", "error"))
            report = {
                "label": label,
                "filename": file_path.name,
                "total_rows": int(len(raw)),
                "total_columns": int(len(raw.columns)),
                "annotated_rows": int(len(annotated)),
                "unannotated_rows": int(len(unannotated)),
                "valid_statistics_rows": int(len(prepared)),
                "excluded_statistics_rows": int(len(excluded)),
                "duplicate_gene_symbols": int(annotated["gene_symbol"].dropna().duplicated().sum()),
                "required_numeric_columns": [
                    "log2fc", "pvalue", "padj"
                ],
                "status": "passed",
            }

        reports.append(report)
        print(f"Rows: {report['total_rows']:,}")
        print(f"Columns: {report['total_columns']}")

    qc_path = Path(settings["output"]["directory"]).parent / "qc"
    qc_path.mkdir(parents=True, exist_ok=True)
    report_path = qc_path / "data_quality_report.json"
    report_path.write_text(
        json.dumps(reports, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(f"\n[QC COMPLETE] Report saved: {report_path}")
    return reports


def _standardize_all(settings: dict) -> dict[str, int]:
    """Create one standardized background table per configured dataset."""
    standardized_dir = (
        Path(settings["output"]["directory"]).parent / "standardized"
    )
    standardized_dir.mkdir(parents=True, exist_ok=True)
    row_counts = {}

    for dataset_name, file_info in settings["input"]["files"].items():
        output_path = standardized_dir / f"{dataset_name}.csv"
        print(f"\n[STANDARDIZE] {dataset_name}")
        result = standardize_deg_file(
            file_info["path"],
            output_path,
            standardized_dir / "unannotated",
            **input_options(settings["input"]),
        )
        row_counts[dataset_name] = int(len(result))
        print(
            f"[SUCCESS] {dataset_name}: "
            f"{len(result):,} annotated rows -> {output_path}"
        )

    return row_counts


def run_pipeline(config_path: str | Path) -> dict:
    """Execute all analysis stages in dependency order."""
    settings = load_config(config_path, project_root=PROJECT_ROOT)
    resolved_config = settings["config_path"]
    results_root = Path(settings["output"]["directory"]).parent
    report_path = results_root / "pipeline_report.json"

    report = {
        "dataset": settings["dataset"]["accession"],
        "config": str(resolved_config),
        "started_at_utc": _now_utc(),
        "status": "running",
        "stages": [],
    }

    def execute_stage(name: str, action: Callable):
        print("\n" + "=" * 72)
        print(f"[PIPELINE] {name}")
        print("=" * 72)
        started = time.perf_counter()
        try:
            result = action()
        except Exception as error:
            report["stages"].append({
                "name": name,
                "status": "failed",
                "elapsed_seconds": round(time.perf_counter() - started, 3),
                "error_type": type(error).__name__,
                "error": str(error),
            })
            report["status"] = "failed"
            report["finished_at_utc"] = _now_utc()
            _write_report(report_path, report)
            print(f"\n[PIPELINE FAILED] {name}: {error}")
            print(f"[PIPELINE REPORT] {report_path}")
            raise

        report["stages"].append({
            "name": name,
            "status": "success",
            "elapsed_seconds": round(time.perf_counter() - started, 3),
        })
        _write_report(report_path, report)
        return result

    try:
        print("[START] Automated GEO analysis pipeline")
        print(f"Dataset: {settings['dataset']['accession']}")
        print(f"Organism: {settings['dataset']['organism']}")
        print(f"Configuration: {resolved_config}")

        execute_stage(
            "1. Download or reuse GEO input files",
            lambda: _ensure_input_files(settings),
        )
        execute_stage(
            "2. Input data quality control",
            lambda: _run_quality_control(settings),
        )
        execute_stage(
            "3. DEG data standardization",
            lambda: _standardize_all(settings),
        )
        execute_stage(
            "4. Differential expression analysis",
            lambda: analyze_all_datasets(config_path=resolved_config),
        )
        execute_stage(
            "5. DEG visualization",
            lambda: visualize_deg(config_path=resolved_config),
        )
        execute_stage(
            "6. GO and KEGG enrichment analysis",
            lambda: run_enrichment(config_path=resolved_config),
        )
        execute_stage(
            "7. Enrichment result visualization",
            lambda: visualize_enrichment(config_path=resolved_config),
        )

        report["status"] = "success"
        report["finished_at_utc"] = _now_utc()
        report["elapsed_seconds"] = round(
            sum(stage["elapsed_seconds"] for stage in report["stages"]),
            3,
        )
        _write_report(report_path, report)

        print("\n" + "=" * 72)
        print("[PIPELINE COMPLETE] All analysis stages finished successfully.")
        print(f"Dataset: {settings['dataset']['accession']}")
        print(f"Stages completed: {len(report['stages'])}")
        print(f"Results directory: {results_root}")
        print(f"Pipeline report: {report_path}")
        print("=" * 72)
        return report

    except Exception:
        raise


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run the complete GEO transcriptomic analysis pipeline."
    )
    parser.add_argument(
        "--config",
        default=str(
            PROJECT_ROOT / "config" / "datasets" / "GSE159984.json"
        ),
        help="Path to the dataset JSON configuration.",
    )
    args = parser.parse_args()
    run_pipeline(args.config)


if __name__ == "__main__":
    main()
