import gzip
from pathlib import Path

from src import run_pipeline as pipeline


def test_ensure_input_files_reuses_valid_cached_gzip(tmp_path, monkeypatch):
    raw_dir = tmp_path / "data" / "raw"
    raw_dir.mkdir(parents=True)
    input_path = raw_dir / "input.tsv.gz"
    with gzip.open(input_path, "wb") as handle:
        handle.write(b"gene_symbol\tlog2fc\tpvalue\tpadj\nGENE1\t1.0\t0.01\t0.02\n")

    monkeypatch.setattr(
        pipeline,
        "download_file",
        lambda *args, **kwargs: (_ for _ in ()).throw(
            AssertionError("cached input should not be downloaded")
        ),
    )

    settings = {
        "input": {
            "directory": raw_dir,
            "base_url": "https://example.org/suppl/",
            "files": {
                "sample": {
                    "filename": input_path.name,
                    "path": input_path,
                }
            },
        }
    }

    records = pipeline._ensure_input_files(settings)

    assert records[0]["status"] == "cached"
    assert records[0]["size_bytes"] == input_path.stat().st_size
    assert (raw_dir / "download_manifest.json").is_file()


def test_ensure_input_files_downloads_missing_file(tmp_path, monkeypatch):
    raw_dir = tmp_path / "data" / "raw"
    input_path = raw_dir / "input.tsv.gz"
    calls = []

    def fake_download(url, destination):
        calls.append((url, Path(destination)))
        Path(destination).parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(destination, "wb") as handle:
            handle.write(b"gene_symbol\tlog2fc\tpvalue\tpadj\nGENE1\t1.0\t0.01\t0.02\n")
        return {
            "filename": Path(destination).name,
            "url": url,
            "size_bytes": Path(destination).stat().st_size,
            "sha256": "test-checksum",
            "status": "success",
        }

    monkeypatch.setattr(pipeline, "download_file", fake_download)

    settings = {
        "input": {
            "directory": raw_dir,
            "base_url": "https://example.org/suppl/",
            "files": {
                "sample": {
                    "filename": input_path.name,
                    "path": input_path,
                }
            },
        }
    }

    records = pipeline._ensure_input_files(settings)

    assert calls == [
        ("https://example.org/suppl/input.tsv.gz", input_path)
    ]
    assert records[0]["status"] == "downloaded"
    assert input_path.is_file()


def test_run_pipeline_executes_all_stages_in_order(tmp_path, monkeypatch):
    config_path = tmp_path / "config.json"
    results_dir = tmp_path / "results"
    settings = {
        "config_path": config_path,
        "dataset": {
            "accession": "GSETEST",
            "organism": "Homo sapiens",
        },
        "input": {"files": {}},
        "output": {"directory": results_dir / "deg"},
    }
    calls = []

    monkeypatch.setattr(
        pipeline,
        "load_config",
        lambda *args, **kwargs: settings,
    )

    stage_functions = [
        ("download", "_ensure_input_files"),
        ("qc", "_run_quality_control"),
        ("standardize", "_standardize_all"),
        ("deg", "analyze_all_datasets"),
        ("deg_visualization", "visualize_deg"),
        ("enrichment", "run_enrichment"),
        ("enrichment_visualization", "visualize_enrichment"),
    ]

    for label, attribute in stage_functions:
        if attribute in {"_ensure_input_files", "_run_quality_control", "_standardize_all"}:
            monkeypatch.setattr(
                pipeline,
                attribute,
                lambda *args, _label=label, **kwargs: calls.append(_label),
            )
        else:
            monkeypatch.setattr(
                pipeline,
                attribute,
                lambda *args, _label=label, **kwargs: calls.append(_label),
            )

    report = pipeline.run_pipeline(config_path)

    assert calls == [label for label, _ in stage_functions]
    assert report["status"] == "success"
    assert len(report["stages"]) == 7
    assert all(stage["status"] == "success" for stage in report["stages"])
    assert (results_dir / "pipeline_report.json").is_file()
