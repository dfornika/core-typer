import os

import pytest

from conftest import make_locidex_db
from core_typer import scheme as scheme_mod

RECORDS = [
    ("locusB_1", "ACGTACGTAA"),
    ("locusB_2", "ACGTACGTAT"),
    ("locusA_7", "TTTTGGGGCC"),
]


@pytest.fixture
def locidex_db(tmp_path):
    db = tmp_path / "db"
    hashes = make_locidex_db(RECORDS, str(db), build_blast=False)
    return str(db), hashes


def test_is_locidex_db(locidex_db, tmp_path):
    db, _ = locidex_db

    assert scheme_mod.is_locidex_db(db)
    assert not scheme_mod.is_locidex_db(str(tmp_path / "nope"))
    assert not scheme_mod.is_locidex_db(str(tmp_path))


def test_resolve_locidex_scheme_paths_and_loci(locidex_db):
    db, _ = locidex_db

    scheme = scheme_mod.resolve_scheme(db)

    assert scheme.is_locidex
    assert scheme.blast_db == os.path.join(db, "blast", "nucleotide", "nucleotide")
    assert scheme.fasta == scheme.blast_db + ".fasta"
    assert scheme.kma_db == os.path.join(db, "kma", "nucleotide")
    # first-appearance order from meta.json, same for either input mode
    assert scheme.locus_ids(is_blast=True) == ["locusB", "locusA"]
    assert scheme.locus_ids(is_blast=False) == ["locusB", "locusA"]


def test_locidex_parse_template_maps_seq_id(locidex_db):
    db, hashes = locidex_db
    scheme = scheme_mod.resolve_scheme(db)

    assert scheme.parse_template("2") == ("locusA", "7", hashes[("locusA", "7")])
    with pytest.raises(ValueError):
        scheme.parse_template("99")


def test_locidex_hashes_are_core_typer_hashes(locidex_db):
    from core_typer.allele_calling import hash_sequence
    db, hashes = locidex_db

    assert hashes[("locusB", "1")] == hash_sequence("ACGTACGTAA")


def test_resolve_prefix_scheme(tmp_path):
    prefix = str(tmp_path / "scheme_db")

    scheme = scheme_mod.resolve_scheme(prefix)

    assert not scheme.is_locidex
    assert scheme.blast_db == prefix and scheme.kma_db == prefix
    assert scheme.fasta == prefix + ".fasta"
    assert scheme.parse_template("locusA_1_5d41402abc4b2a76b9719d911017c592") == (
        "locusA", "1", "5d41402abc4b2a76b9719d911017c592")


def test_locidex_nucleotide_prefix_uses_config_name(tmp_path):
    import json
    (tmp_path / "config.json").write_text(json.dumps({"nucleotide_db_name": "nt"}))

    assert scheme_mod.locidex_nucleotide_prefix(str(tmp_path)) == str(tmp_path / "blast" / "nt" / "nt")


def test_kma_index_is_complete(tmp_path):
    prefix = str(tmp_path / "idx")
    assert not scheme_mod.kma_index_is_complete(prefix)

    (tmp_path / "idx.name").write_text("a\n")
    (tmp_path / "idx.comp.b").write_text("")
    assert not scheme_mod.kma_index_is_complete(prefix)  # truncated

    (tmp_path / "idx.comp.b").write_text("x")
    assert scheme_mod.kma_index_is_complete(prefix)
