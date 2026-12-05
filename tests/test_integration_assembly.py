"""
End-to-end tests for blast-based CDS input, against the same small synthetic
cgMLST scheme used by test_integration.py (see scripts/synthetic_scheme.py).
These require blastn and makeblastdb on PATH, and are skipped otherwise.

These drive the blast path via --cds rather than --assembly: the synthetic
"genome" is a bare concatenation of allele sequences, not a genome with real
ORFs, so it exercises the blast/parse/call path directly without depending on
pyrodigal gene prediction (which --assembly would run first).
"""
import csv
import os
import shutil
import subprocess
import sys

import pytest

import synthetic_scheme

BLASTN = shutil.which("blastn")
MAKEBLASTDB = shutil.which("makeblastdb")

pytestmark = pytest.mark.skipif(
    not (BLASTN and MAKEBLASTDB),
    reason="blastn and makeblastdb must both be on PATH for assembly-input integration tests",
)


def _run_core_typer(cds, scheme_db, outdir, tmpdir, min_identity=100.0, min_coverage=100.0, allele_format="id", sample_id=None):
    subprocess.run(
        [
            sys.executable, "-m", "core_typer",
            "--cds", cds,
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
def synthetic_scheme_blastdb(tmp_path):
    scheme_dir = tmp_path / "scheme"
    scheme_records, true_genome_sequence, true_profile = synthetic_scheme.generate_scheme(
        num_loci=10, alleles_per_locus=3, locus_length=300, seed=42,
    )
    scheme_dir.mkdir()
    scheme_fasta = scheme_dir / "scheme_db.fasta"
    genome_fasta = scheme_dir / "true_genome.fasta"
    synthetic_scheme.write_fasta(scheme_records, str(scheme_fasta))
    synthetic_scheme.write_fasta([("synthetic_genome", true_genome_sequence)], str(genome_fasta))

    scheme_db = str(scheme_dir / "scheme_db")
    subprocess.run(
        ["makeblastdb", "-in", str(scheme_fasta), "-dbtype", "nucl", "-out", scheme_db],
        check=True, capture_output=True, text=True,
    )

    return scheme_db, str(genome_fasta), true_profile


def test_assembly_exact_match_calls_true_profile(tmp_path, synthetic_scheme_blastdb):
    scheme_db, genome_fasta, true_profile = synthetic_scheme_blastdb

    outdir = tmp_path / "out"
    _run_core_typer(genome_fasta, scheme_db, str(outdir), str(tmp_path / "tmp"))

    assert _read_profile(str(outdir)) == true_profile


def test_assembly_depth_is_none(tmp_path, synthetic_scheme_blastdb):
    scheme_db, genome_fasta, true_profile = synthetic_scheme_blastdb

    outdir = tmp_path / "out"
    _run_core_typer(genome_fasta, scheme_db, str(outdir), str(tmp_path / "tmp"))

    with open(outdir / "allele_calls.csv") as f:
        rows = list(csv.DictReader(f))

    assert all(row["depth"] == "" for row in rows)


def test_assembly_persists_blast_hits_with_header(tmp_path, synthetic_scheme_blastdb):
    from core_typer import parsers

    scheme_db, genome_fasta, true_profile = synthetic_scheme_blastdb

    outdir = tmp_path / "out"
    _run_core_typer(genome_fasta, scheme_db, str(outdir), str(tmp_path / "tmp"))

    blast_hits = outdir / "blast_hits.tsv"
    assert blast_hits.is_file()
    lines = blast_hits.read_text().splitlines()
    assert lines[0] == "\t".join(parsers.BLAST_OUTFMT_FIELDS)
    assert len(lines) > 1


def test_hash_profile_with_hash_prepared_scheme(tmp_path):
    scheme_records, true_genome_sequence, true_profile = synthetic_scheme.generate_scheme(
        num_loci=10, alleles_per_locus=3, locus_length=300, seed=42,
    )
    hashed_records = _hash_scheme_records(scheme_records)
    scheme_dir = tmp_path / "scheme"
    scheme_dir.mkdir()
    scheme_fasta = scheme_dir / "scheme_db.fasta"
    genome_fasta = scheme_dir / "true_genome.fasta"
    synthetic_scheme.write_fasta(hashed_records, str(scheme_fasta))
    synthetic_scheme.write_fasta([("synthetic_genome", true_genome_sequence)], str(genome_fasta))
    scheme_db = str(scheme_dir / "scheme_db")
    subprocess.run(
        ["makeblastdb", "-in", str(scheme_fasta), "-dbtype", "nucl", "-out", scheme_db],
        check=True, capture_output=True, text=True,
    )

    outdir = tmp_path / "out"
    _run_core_typer(str(genome_fasta), scheme_db, str(outdir), str(tmp_path / "tmp"), allele_format="hash")

    hash_by_locus_allele = {}
    for header, _seq in hashed_records:
        locus_id, allele_id, allele_hash = header.rsplit("_", 2)
        hash_by_locus_allele[(locus_id, allele_id)] = allele_hash
    expected = {locus_id: hash_by_locus_allele[(locus_id, allele_id)] for locus_id, allele_id in true_profile.items()}

    assert _read_profile(str(outdir)) == expected
    # sample id defaults to the input file name without its extension
    assert _read_profile_sample_ids(str(outdir)) == {"true_genome"}


def test_locidex_db_cds_profile(tmp_path):
    from conftest import make_locidex_db
    scheme_records, true_genome_sequence, true_profile = synthetic_scheme.generate_scheme(
        num_loci=10, alleles_per_locus=3, locus_length=300, seed=42,
    )
    db = tmp_path / "locidex_db"
    hashes = make_locidex_db(scheme_records, str(db))
    genome_fasta = tmp_path / "true_genome.fasta"
    synthetic_scheme.write_fasta([("synthetic_genome", true_genome_sequence)], str(genome_fasta))

    outdir = tmp_path / "out"
    _run_core_typer(str(genome_fasta), str(db), str(outdir), str(tmp_path / "tmp"), allele_format="hash")

    expected = {locus_id: hashes[(locus_id, allele_id)] for locus_id, allele_id in true_profile.items()}
    assert _read_profile(str(outdir)) == expected

    # allele ids come from meta.json locus_uid
    outdir_id = tmp_path / "out_id"
    _run_core_typer(str(genome_fasta), str(db), str(outdir_id), str(tmp_path / "tmp"), allele_format="id")
    assert _read_profile(str(outdir_id)) == true_profile
