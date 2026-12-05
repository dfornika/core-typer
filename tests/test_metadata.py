import argparse
import datetime
import json

from core_typer import metadata
from core_typer import scheme as scheme_mod


def make_args(**overrides):
    args = dict(R1=None, R2=None, assembly=None, cds=None, scheme=None, outdir="out", tmpdir="tmp",
                threads=1, min_identity=100.0, min_coverage=100.0, allele_format="hash", sample_id=None)
    args.update(overrides)
    return argparse.Namespace(**args)


def test_md5_file(tmp_path):
    path = tmp_path / "f.txt"
    path.write_text("hello")
    assert metadata.md5_file(str(path)) == "5d41402abc4b2a76b9719d911017c592"
    assert metadata.md5_file(str(tmp_path / "missing")) is None


def test_novel_allele_status_counts():
    calls = [{"novel_allele_status": "hashed"}, {"novel_allele_status": None}, {"novel_allele_status": "hashed"},
             {"novel_allele_status": "internal_stop"}, {}]
    assert metadata.novel_allele_status_counts(calls) == {"hashed": 2, "internal_stop": 1}


def test_build_run_metadata_for_locidex_db(tmp_path):
    db = tmp_path / "db"
    (db / "blast" / "nucleotide").mkdir(parents=True)
    (db / "config.json").write_text(json.dumps({"db_name": "test_db", "db_version": "1.0.0"}))
    (db / "meta.json").write_text(json.dumps({"meta": {}}))
    (db / "blast" / "nucleotide" / "nucleotide.fasta").write_text(">1\nACGT\n")
    cds = tmp_path / "cds.fasta"
    cds.write_text(">c1\nACGT\n")
    args = make_args(cds=str(cds), scheme=str(db))
    scheme = scheme_mod.resolve_scheme(str(db))
    started = datetime.datetime(2026, 1, 1, tzinfo=datetime.timezone.utc)
    finished = started + datetime.timedelta(seconds=12.34)

    run_metadata = metadata.build_run_metadata(
        args, "s1", scheme, 5, started, finished, {"num_loci": 5}, [{"novel_allele_status": "hashed"}],
        {"allele_profile": str(tmp_path / "out" / "allele_profile.csv")},
    )

    assert run_metadata["sample_id"] == "s1"
    assert run_metadata["input_type"] == "cds"
    assert run_metadata["duration_seconds"] == 12.3
    assert run_metadata["started_at"] == "2026-01-01T00:00:00+00:00"
    assert run_metadata["inputs"] == {"cds": {"path": str(cds), "size_bytes": 9, "md5": metadata.md5_file(str(cds))}}
    assert run_metadata["scheme"]["type"] == "locidex"
    assert run_metadata["scheme"]["num_loci"] == 5
    assert run_metadata["scheme"]["locidex_config"]["db_version"] == "1.0.0"
    assert run_metadata["scheme"]["fasta"]["md5"]
    assert "cds" not in run_metadata["parameters"] and run_metadata["parameters"]["allele_format"] == "hash"
    assert run_metadata["summary"] == {"num_loci": 5, "novel_allele_status_counts": {"hashed": 1}}
    assert "blastn" in run_metadata["tool_versions"] and "kma" not in run_metadata["tool_versions"]
    json.dumps(run_metadata)  # serializable
