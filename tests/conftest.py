"""Shared pytest configuration for fresh-clone and integration runs."""
import json
from pathlib import Path

import pytest


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _integration_pipeline_completed() -> bool:
    """Run data-dependent tests only after the one-command pipeline succeeds."""
    report_path = PROJECT_ROOT / "results" / "pipeline_report.json"
    if not report_path.is_file():
        return False
    try:
        report = json.loads(report_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    return report.get("status") == "success"


def pytest_collection_modifyitems(items):
    """Skip integration tests on a fresh clone before data/results exist."""
    if _integration_pipeline_completed():
        return

    skip_marker = pytest.mark.skip(
        reason=(
            "실제 데이터와 분석 결과가 필요합니다. "
            "먼저 `python -m src.run_pipeline --config "
            "config/datasets/GSE159984.json`을 성공적으로 실행하세요."
        )
    )
    for item in items:
        if item.get_closest_marker("integration"):
            item.add_marker(skip_marker)
