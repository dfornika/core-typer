"""
End-to-end tests against a small synthetic cgMLST scheme (see
scripts/synthetic_scheme.py). These require kma, kma_index, and wgsim on
PATH, and are skipped otherwise - they're meant to activate once a full
core-typer environment (not just the unit-test dependencies) is available.
"""
import csv
import json
import os
import shutil
import subprocess
import sys

import pytest

import simulate_reads
import synthetic_scheme

KMA_INDEX = shutil.which("kma_index")
KMA = shutil.which("kma")
WGSIM = shutil.which("wgsim")

pytestmark = pytest.mark.skipif(
    not (KMA_INDEX and KMA and WGSIM),
    reason="kma, kma_index, and wgsim must all be on PATH for end-to-end integration tests",
)


def _run_core_typer(r1, r2, scheme_db, outdir, tmpdir, min_identity=100.0, min_coverage=100.0, allele_format="id", sample_id=None):
    subprocess.run(
        [
            sys.executable, "-m", "core_typer",
            "--R1", r1,
            "--R2", r2,
            "--scheme", scheme_db,
            "--outdir", outdir,
            "--tmpdir", tmpdir,
            "--min-identity", str(min_identity),
            "--min-coverage", str(min_coverage),
            "--no-cleanup",
            "--allele-format", allele_format,
        ] + (["--sample-id", sample_id] if sample_id else []),
        check=True, capture_output=True, text=True,
    )


def _read_profile(outdir):
    with open(os.path.join(outdir, "allele_profile.csv")) as f:
        rows = list(csv.DictReader(f))
    return {row["locus_id"]: row["allele"] for row in rows}


def _read_profile_sample_ids(outdir):
    with open(os.path.join(outdir, "allele_profile.csv")) as f:
        return {row["sample_id"] for row in csv.DictReader(f)}


def _hash_scheme_records(scheme_records):
    """Rewrite "<locus>_<allele>" headers to the hash-prepared "<locus>_<allele>_<md5>" form."""
    from core_typer.allele_calling import hash_sequence
    return [(f"{header}_{hash_sequence(seq)}", seq) for header, seq in scheme_records]


@pytest.fixture
def synthetic_scheme_db(tmp_path):
    scheme_dir = tmp_path / "scheme"
    scheme_records, true_genome_sequence, true_profile = synthetic_scheme.generate_scheme(
        num_loci=10, alleles_per_locus=3, locus_length=300, seed=42,
    )
    scheme_dir.mkdir()
    scheme_fasta = scheme_dir / "scheme.fasta"
    genome_fasta = scheme_dir / "true_genome.fasta"
    synthetic_scheme.write_fasta(scheme_records, str(scheme_fasta))
    synthetic_scheme.write_fasta([("synthetic_genome", true_genome_sequence)], str(genome_fasta))

    scheme_db = str(scheme_dir / "scheme_db")
    subprocess.run(["kma_index", "-i", str(scheme_fasta), "-o", scheme_db], check=True, capture_output=True, text=True)

    return scheme_db, str(genome_fasta), true_profile


def test_exact_high_depth_reads_call_true_profile(tmp_path, synthetic_scheme_db):
    scheme_db, genome_fasta, true_profile = synthetic_scheme_db

    reads_dir = tmp_path / "reads"
    r1, r2 = simulate_reads.simulate(
        genome_fasta=genome_fasta, outdir=str(reads_dir),
        depth=50, read_length=125, error_rate=0.0, mutation_rate=0.0, seed=42,
    )

    outdir = tmp_path / "out"
    _run_core_typer(r1, r2, scheme_db, str(outdir), str(tmp_path / "tmp"))

    assert _read_profile(str(outdir)) == true_profile


def test_low_depth_reads_reduce_percent_called(tmp_path, synthetic_scheme_db):
    scheme_db, genome_fasta, true_profile = synthetic_scheme_db

    reads_dir = tmp_path / "reads"
    r1, r2 = simulate_reads.simulate(
        genome_fasta=genome_fasta, outdir=str(reads_dir),
        depth=1, read_length=125, error_rate=0.02, mutation_rate=0.0, seed=42,
    )

    outdir = tmp_path / "out"
    _run_core_typer(r1, r2, scheme_db, str(outdir), str(tmp_path / "tmp"))

    with open(outdir / "qc.csv") as f:
        qc_row = list(csv.DictReader(f))[0]

    assert float(qc_row["percent_called"]) < 100.0


def test_hash_profile_with_hash_prepared_scheme(tmp_path):
    scheme_records, true_genome_sequence, true_profile = synthetic_scheme.generate_scheme(
        num_loci=10, alleles_per_locus=3, locus_length=300, seed=42,
    )
    hashed_records = _hash_scheme_records(scheme_records)
    scheme_dir = tmp_path / "scheme"
    scheme_dir.mkdir()
    scheme_fasta = scheme_dir / "scheme.fasta"
    genome_fasta = scheme_dir / "true_genome.fasta"
    synthetic_scheme.write_fasta(hashed_records, str(scheme_fasta))
    synthetic_scheme.write_fasta([("synthetic_genome", true_genome_sequence)], str(genome_fasta))
    scheme_db = str(scheme_dir / "scheme_db")
    subprocess.run(["kma_index", "-i", str(scheme_fasta), "-o", scheme_db], check=True, capture_output=True, text=True)

    r1, r2 = simulate_reads.simulate(
        genome_fasta=str(genome_fasta), outdir=str(tmp_path / "reads"),
        depth=50, read_length=125, error_rate=0.0, mutation_rate=0.0, seed=42,
    )
    outdir = tmp_path / "out"
    _run_core_typer(r1, r2, scheme_db, str(outdir), str(tmp_path / "tmp"), allele_format="hash", sample_id="synthetic1")

    hash_by_locus_allele = {}
    for header, _seq in hashed_records:
        locus_id, allele_id, allele_hash = header.rsplit("_", 2)
        hash_by_locus_allele[(locus_id, allele_id)] = allele_hash
    expected = {locus_id: hash_by_locus_allele[(locus_id, allele_id)] for locus_id, allele_id in true_profile.items()}

    assert _read_profile(str(outdir)) == expected
    assert _read_profile_sample_ids(str(outdir)) == {"synthetic1"}


def test_hash_format_rejects_unhashed_scheme(tmp_path, synthetic_scheme_db):
    scheme_db, genome_fasta, true_profile = synthetic_scheme_db
    r1, r2 = simulate_reads.simulate(
        genome_fasta=genome_fasta, outdir=str(tmp_path / "reads"),
        depth=5, read_length=125, error_rate=0.0, mutation_rate=0.0, seed=42,
    )

    with pytest.raises(subprocess.CalledProcessError):
        _run_core_typer(r1, r2, scheme_db, str(tmp_path / "out"), str(tmp_path / "tmp"), allele_format="hash")


def test_locidex_db_reads_builds_kma_index_and_calls_hashes(tmp_path):
    from conftest import make_locidex_db
    scheme_records, true_genome_sequence, true_profile = synthetic_scheme.generate_scheme(
        num_loci=10, alleles_per_locus=3, locus_length=300, seed=42,
    )
    db = tmp_path / "locidex_db"
    hashes = make_locidex_db(scheme_records, str(db), build_blast=False)
    genome_fasta = tmp_path / "true_genome.fasta"
    synthetic_scheme.write_fasta([("synthetic_genome", true_genome_sequence)], str(genome_fasta))
    r1, r2 = simulate_reads.simulate(
        genome_fasta=str(genome_fasta), outdir=str(tmp_path / "reads"),
        depth=50, read_length=125, error_rate=0.0, mutation_rate=0.0, seed=42,
    )

    outdir = tmp_path / "out"
    _run_core_typer(r1, r2, str(db), str(outdir), str(tmp_path / "tmp"), allele_format="hash")

    expected = {locus_id: hashes[(locus_id, allele_id)] for locus_id, allele_id in true_profile.items()}
    assert _read_profile(str(outdir)) == expected
    # the kma index is cached inside the db for later runs
    assert (db / "kma" / "nucleotide.comp.b").stat().st_size > 0
    # per-locus evidence and run metadata
    calls = list(csv.DictReader(open(outdir / "allele_calls.csv")))
    assert all(row["allele"] == expected[row["locus_id"]] for row in calls)
    assert all(float(row["depth"]) > 0 for row in calls)
    run_metadata = json.loads((outdir / "run_metadata.json").read_text())
    assert run_metadata["input_type"] == "reads"
    assert run_metadata["scheme"]["type"] == "locidex"
    assert set(run_metadata["inputs"]) == {"R1", "R2"}
    assert run_metadata["tool_versions"]["kma"].startswith("KMA")
    assert run_metadata["parameters"]["allele_format"] == "hash"


def test_reads_second_pass_flags_duplicated_locus(tmp_path):
    """A locus present twice in the genome draws ~2x the reads: the second
    pass's depth evidence flags it (copy_number ~2); other loci stay ~1."""
    from conftest import make_locidex_db
    scheme_records, genome, true_profile = synthetic_scheme.generate_scheme(
        num_loci=12, alleles_per_locus=3, locus_length=600, seed=7,
    )
    seqs = dict(scheme_records)
    duplicated = "locus004"
    extra_copy = seqs[f"{duplicated}_{true_profile[duplicated]}"]
    genome = genome + "ACGTTGCA" * 25 + extra_copy + "TTGACCAG" * 25
    db = tmp_path / "locidex_db"
    make_locidex_db(scheme_records, str(db), build_blast=False)
    genome_fasta = tmp_path / "genome.fasta"
    synthetic_scheme.write_fasta([("genome", genome)], str(genome_fasta))
    r1, r2 = simulate_reads.simulate(
        genome_fasta=str(genome_fasta), outdir=str(tmp_path / "reads"),
        depth=60, read_length=125, error_rate=0.0, mutation_rate=0.0, seed=3,
    )

    outdir = tmp_path / "out"
    _run_core_typer(r1, r2, str(db), str(outdir), str(tmp_path / "tmp"), allele_format="hash")

    calls = {row["locus_id"]: row for row in csv.DictReader(open(outdir / "allele_calls.csv"))}
    dup = calls[duplicated]
    assert dup["multicopy"] == "True"
    assert "depth" in dup["multicopy_evidence"]
    assert 1.7 <= float(dup["copy_number"]) <= 2.5
    others = [row for locus, row in calls.items() if locus != duplicated]
    assert all(row["multicopy"] == "False" for row in others)
    # (no lower bound: the first locus sits at the contig's edge, where simulated pairs thin out)
    assert all(float(row["copy_number"]) <= 1.4 for row in others)
    qc_row = list(csv.DictReader(open(outdir / "qc.csv")))[0]
    assert qc_row["num_possible_multicopy_loci"] == "1"
