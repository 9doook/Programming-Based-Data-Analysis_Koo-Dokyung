
"""
GSE159984 DEG 분석 자동 테스트

DEG 선별 기준, 발현 변화 방향, 결측 주석 처리,
실제 분석 결과 파일의 일관성을 검증한다.
"""

import pandas as pd
import pytest

from config.analysis_config import (
    DATA_FILES,
    DEG_DIR,
    PADJ_THRESHOLD,
    LOG2FC_THRESHOLD,
)

from src.analyze_deg import filter_deg, load_deg_data, get_unannotated_mask


def test_filter_deg():
    """DEG 선별 및 상향·하향 조절 분류를 검증한다."""

    df = pd.DataFrame({
        "ensembl_id_original": [
            "gene1", "gene2", "gene3", "gene4",
            "gene5", "gene6", "gene7",
        ],
        "padj": [
            0.01, 0.01, PADJ_THRESHOLD, 0.01,
            0.01, 0.01, 0.01,
        ],
        "log2FoldChange": [
            LOG2FC_THRESHOLD + 0.5,
            -LOG2FC_THRESHOLD - 0.5,
            LOG2FC_THRESHOLD + 0.5,
            LOG2FC_THRESHOLD,
            -LOG2FC_THRESHOLD,
            0.1,
            LOG2FC_THRESHOLD + 0.5,
        ],
        "gene_id": [
            "1", "2", "3", "4", "5", "6", None,
        ],
    })

    significant, upregulated, downregulated = filter_deg(df)

    # 유의한 DEG 선별 결과 확인
    assert set(significant["ensembl_id_original"]) == {
        "gene1", "gene2", "gene7",
    }

    # 상향 조절 유전자 확인
    assert set(upregulated["ensembl_id_original"]) == {
        "gene1", "gene7",
    }

    # 하향 조절 유전자 확인
    assert set(downregulated["ensembl_id_original"]) == {
        "gene2",
    }

    # 전체 DEG 수와 상향·하향 조절 유전자 수의 합 비교
    assert len(significant) == (
        len(upregulated) + len(downregulated)
    )


def test_missing_annotation():
    """유전자 주석이 없어도 DEG 기준을 충족하면 유지되는지 검증한다."""

    df = pd.DataFrame({
        "ensembl_id_original": ["ENSG00000000001"],
        "gene_id": [None],
        "short_id": [None],
        "padj": [0.01],
        "log2FoldChange": [LOG2FC_THRESHOLD + 0.5],
    })

    significant, upregulated, downregulated = filter_deg(df)

    assert len(significant) == 1
    assert len(upregulated) == 1
    assert len(downregulated) == 0

    assert significant["gene_id"].isna().all()


@pytest.mark.integration
@pytest.mark.parametrize("dataset_name", list(DATA_FILES))
def test_saved_deg_results(dataset_name):
    """실제 원본 데이터와 주석 보존형 DEG 출력의 일관성을 검증한다."""

    summary_path = DEG_DIR / "deg_summary.csv"
    dataset_dir = DEG_DIR / dataset_name

    result_paths = {
        "all": dataset_dir / "all_deg.csv",
        "up": dataset_dir / "upregulated.csv",
        "down": dataset_dir / "downregulated.csv",
        "unannotated": (
            DEG_DIR / "unannotated"
            / f"{dataset_name}_unannotated_deg.csv"
        ),
    }

    assert DATA_FILES[dataset_name].exists()
    assert summary_path.exists()
    for path in result_paths.values():
        assert path.exists(), f"DEG 결과 파일이 없습니다: {path}"

    original = load_deg_data(DATA_FILES[dataset_name])
    expected = original[
        (original["padj"] < PADJ_THRESHOLD)
        & (
            original["log2FoldChange"].abs()
            > LOG2FC_THRESHOLD
        )
    ]
    expected_up = expected[
        expected["log2FoldChange"] > LOG2FC_THRESHOLD
    ]
    expected_down = expected[
        expected["log2FoldChange"] < -LOG2FC_THRESHOLD
    ]

    expected_unannotated_mask = get_unannotated_mask(expected)
    expected_unannotated = expected.loc[
        expected_unannotated_mask
    ]
    expected_annotated = expected.loc[
        ~expected_unannotated_mask
    ]

    expected_up_annotated = expected_up.loc[
        ~get_unannotated_mask(expected_up)
    ]
    expected_down_annotated = expected_down.loc[
        ~get_unannotated_mask(expected_down)
    ]

    all_deg = pd.read_csv(result_paths["all"])
    upregulated = pd.read_csv(result_paths["up"])
    downregulated = pd.read_csv(result_paths["down"])
    unannotated = pd.read_csv(result_paths["unannotated"])
    summary = pd.read_csv(summary_path)

    selected = summary[summary["dataset"] == dataset_name]
    assert len(selected) == 1
    row = selected.iloc[0]

    columns = [
        "ensembl_id_original",
        "padj",
        "log2FoldChange",
    ]

    for actual, reference in [
        (all_deg, expected_annotated),
        (upregulated, expected_up_annotated),
        (downregulated, expected_down_annotated),
        (unannotated, expected_unannotated),
    ]:
        pd.testing.assert_frame_equal(
            actual[columns].reset_index(drop=True),
            reference[columns].reset_index(drop=True),
            check_dtype=False,
        )

    assert len(all_deg) + len(unannotated) == len(expected)
    assert len(all_deg) == len(upregulated) + len(downregulated)

    assert row["total_genes"] == len(original)
    assert row["significant_deg"] == len(expected)
    assert row["upregulated"] == len(expected_up)
    assert row["downregulated"] == len(expected_down)
    assert row["annotated_significant_deg"] == len(expected_annotated)
    assert row["unannotated_significant_deg"] == len(expected_unannotated)
