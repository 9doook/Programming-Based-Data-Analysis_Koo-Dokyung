
"""
Universal GEO Transcriptome Analysis Configuration Loader.

Loads and validates dataset information, input files,
analysis thresholds, enrichment settings, and output paths.
"""

import json
import math
import re

from pathlib import Path
from typing import Any


PROJECT_ROOT = Path(__file__).resolve().parents[1]

GEO_ACCESSION_PATTERN = re.compile(r"^GSE\d+$")


# Default enrichment libraries for backward compatibility.
DEFAULT_ENRICHMENT_LIBRARIES = {
    "go_bp": "GO_Biological_Process_2023",
    "go_mf": "GO_Molecular_Function_2023",
    "go_cc": "GO_Cellular_Component_2023",
    "kegg": "KEGG_2021_Human",
}


def _require_mapping(value: Any, name: str) -> dict:
    """Validate that a configuration item is a JSON object."""

    if not isinstance(value, dict):
        raise ValueError(
            f"{name}은 JSON 객체여야 합니다."
        )

    return value


def _require_string(value: Any, name: str) -> str:
    """Validate a required non-empty string."""

    if not isinstance(value, str) or not value.strip():
        raise ValueError(
            f"{name}은 비어 있지 않은 문자열이어야 합니다."
        )

    return value.strip()


def _resolve_relative_path(
    root: Path,
    value: str,
    name: str,
) -> Path:
    """Resolve a project-relative path safely."""

    value = _require_string(value, name)
    relative_path = Path(value)

    if relative_path.is_absolute():
        raise ValueError(
            f"{name}에는 프로젝트 기준 상대 경로를 사용해야 합니다."
        )

    resolved = (root / relative_path).resolve()

    if not resolved.is_relative_to(root.resolve()):
        raise ValueError(
            f"{name}이 프로젝트 폴더 외부를 가리킬 수 없습니다."
        )

    return resolved


def _validate_probability(value: Any, name: str) -> float:
    """Validate a probability threshold in the interval (0, 1]."""

    try:
        threshold = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(
            f"{name}은 숫자여야 합니다."
        ) from error

    if not math.isfinite(threshold):
        raise ValueError(
            f"{name}은 유한한 값이어야 합니다."
        )

    if not 0 < threshold <= 1:
        raise ValueError(
            f"{name}은 0 초과 1 이하여야 합니다."
        )

    return threshold


def load_config(
    config_path: str | Path,
    project_root: str | Path | None = None,
) -> dict[str, Any]:
    """
    Load and validate a GEO dataset configuration.

    Parameters
    ----------
    config_path:
        Path to the dataset JSON configuration.

    project_root:
        Project root used to resolve relative paths.
        Defaults to PROJECT_ROOT.

    Returns
    -------
    dict
        Validated configuration with resolved paths.
    """

    root = Path(
        project_root or PROJECT_ROOT
    ).resolve()

    config_file = Path(config_path)

    if not config_file.is_absolute():
        config_file = root / config_file

    config_file = config_file.resolve()

    if not config_file.is_file():
        raise FileNotFoundError(
            f"설정 파일을 찾을 수 없습니다: {config_file}"
        )

    try:
        with config_file.open(
            "r",
            encoding="utf-8-sig",
        ) as file:
            raw = json.load(file)

    except json.JSONDecodeError as error:
        raise ValueError(
            f"JSON 형식이 올바르지 않습니다: {error}"
        ) from error

    raw = _require_mapping(raw, "설정 파일")

    # --------------------------------------------------------
    # 1. Dataset information
    # --------------------------------------------------------

    dataset = _require_mapping(
        raw.get("dataset"),
        "dataset",
    )

    accession = _require_string(
        dataset.get("accession"),
        "dataset.accession",
    ).upper()

    if not GEO_ACCESSION_PATTERN.fullmatch(accession):
        raise ValueError(
            "dataset.accession은 GSE와 숫자로 구성되어야 합니다."
        )

    title = _require_string(
        dataset.get("title"),
        "dataset.title",
    )

    organism = _require_string(
        dataset.get("organism"),
        "dataset.organism",
    )

    # --------------------------------------------------------
    # 2. Input data information
    # --------------------------------------------------------

    input_config = _require_mapping(
        raw.get("input"),
        "input",
    )

    input_type = _require_string(
        input_config.get("type"),
        "input.type",
    )

    if input_type != "precomputed_deg":
        raise ValueError(
            "현재 지원하는 입력 유형은 precomputed_deg입니다."
        )

    input_directory = _resolve_relative_path(
        root,
        input_config.get("directory", "data/raw"),
        "input.directory",
    )

    files = _require_mapping(
        input_config.get("files"),
        "input.files",
    )

    if not files:
        raise ValueError(
            "input.files에 하나 이상의 데이터 파일이 필요합니다."
        )

    resolved_files = {}

    for label, filename in files.items():

        label = _require_string(
            label,
            "input.files의 그룹 이름",
        )

        filename = _require_string(
            filename,
            f"input.files.{label}",
        )

        file_path = _resolve_relative_path(
            input_directory,
            filename,
            f"input.files.{label}",
        )

        resolved_files[label] = {
            "filename": filename,
            "path": file_path,
        }

    column_mapping = _require_mapping(input_config.get("column_mapping", {}), "input.column_mapping")
    allowed = {"gene_symbol", "ensembl_id", "log2fc", "pvalue", "padj", "base_mean", "description", "biotype"}
    if any(not isinstance(k, str) or not k.strip() or not isinstance(v, str) or v not in allowed for k, v in column_mapping.items()):
        raise ValueError("Invalid input.column_mapping")
    if len(set(column_mapping.values())) != len(column_mapping):
        raise ValueError("Duplicate column mapping targets")
    missing_policy = input_config.get("missing_statistics_policy", "error")
    duplicate_policy = input_config.get("duplicate_symbol_policy", "error")
    if missing_policy not in ("error", "exclude_and_save"):
        raise ValueError("Invalid missing_statistics_policy")
    if duplicate_policy not in ("error", "preserve_unique_ensembl"):
        raise ValueError("Invalid duplicate_symbol_policy")
    base_url = input_config.get("base_url")

    if base_url is not None:

        base_url = _require_string(
            base_url,
            "input.base_url",
        )

        if not base_url.startswith(("https://", "http://")):
            raise ValueError(
                "input.base_url은 HTTP 또는 HTTPS 주소여야 합니다."
            )

        base_url = base_url.rstrip("/") + "/"

    # --------------------------------------------------------
    # 3. Differential expression analysis settings
    # --------------------------------------------------------

    analysis = _require_mapping(
        raw.get("analysis", {}),
        "analysis",
    )

    padj_threshold = _validate_probability(
        analysis.get("padj_threshold", 0.05),
        "padj_threshold",
    )

    try:
        log2fc_threshold = float(
            analysis.get("log2fc_threshold", 0.58)
        )

    except (TypeError, ValueError) as error:
        raise ValueError(
            "log2fc_threshold는 숫자여야 합니다."
        ) from error

    if not math.isfinite(log2fc_threshold):
        raise ValueError(
            "log2fc_threshold는 유한한 값이어야 합니다."
        )

    if log2fc_threshold < 0:
        raise ValueError(
            "log2fc_threshold는 0 이상이어야 합니다."
        )

    # --------------------------------------------------------
    # 4. Functional enrichment analysis settings
    # --------------------------------------------------------

    enrichment = _require_mapping(
        raw.get("enrichment", {}),
        "enrichment",
    )

    fdr_threshold = _validate_probability(
        enrichment.get("fdr_threshold", 0.05),
        "enrichment.fdr_threshold",
    )

    gene_set_libraries = enrichment.get(
        "gene_set_libraries",
        DEFAULT_ENRICHMENT_LIBRARIES,
    )

    gene_set_libraries = _require_mapping(
        gene_set_libraries,
        "enrichment.gene_set_libraries",
    )

    if not gene_set_libraries:
        raise ValueError(
            "gene_set_libraries에 하나 이상의 라이브러리가 필요합니다."
        )

    validated_libraries = {}

    for library_key, library_name in gene_set_libraries.items():

        library_key = _require_string(
            library_key,
            "gene_set_libraries의 키",
        )

        library_name = _require_string(
            library_name,
            f"gene_set_libraries.{library_key}",
        )

        validated_libraries[library_key] = library_name

    # --------------------------------------------------------
    # 5. Output directory
    # --------------------------------------------------------

    output = _require_mapping(
        raw.get("output", {}),
        "output",
    )

    output_directory = _resolve_relative_path(
        root,
        output.get(
            "directory",
            f"results/{accession}",
        ),
        "output.directory",
    )

    # --------------------------------------------------------
    # 6. Return validated configuration
    # --------------------------------------------------------

    return {
        "dataset": {
            "accession": accession,
            "title": title,
            "organism": organism,
        },
        "input": {
            "type": input_type,
            "directory": input_directory,
            "base_url": base_url,
            "files": resolved_files,
            "column_mapping": column_mapping,
            "missing_statistics_policy": missing_policy,
            "duplicate_symbol_policy": duplicate_policy,
        },
        "analysis": {
            "padj_threshold": padj_threshold,
            "log2fc_threshold": log2fc_threshold,
        },
        "enrichment": {
            "fdr_threshold": fdr_threshold,
            "gene_set_libraries": validated_libraries,
        },
        "output": {
            "directory": output_directory,
        },
        "config_path": config_file,
        "project_root": root,
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="GEO analysis configuration validator"
    )

    parser.add_argument(
        "--config",
        required=True,
        help="Path to dataset configuration JSON",
    )

    args = parser.parse_args()

    settings = load_config(args.config)

    print("[SUCCESS] Configuration loaded")
    print(f"Dataset: {settings['dataset']['accession']}")
    print(f"Organism: {settings['dataset']['organism']}")
    print(f"Input files: {len(settings['input']['files'])}")

    print(
        "Adjusted p-value threshold:",
        settings["analysis"]["padj_threshold"],
    )

    print(
        "Log2FC threshold:",
        settings["analysis"]["log2fc_threshold"],
    )

    print(
        "Enrichment FDR threshold:",
        settings["enrichment"]["fdr_threshold"],
    )

    print(
        "Gene set libraries:",
        settings["enrichment"]["gene_set_libraries"],
    )

    print(f"Output: {settings['output']['directory']}")
