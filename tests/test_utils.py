import argparse

import pytest

from core_typer import utils


class DummyParser:
    def print_help(self):
        pass


def make_args(**overrides):
    defaults = {'R1': None, 'R2': None, 'assembly': None, 'cds': None, 'scheme': None, 'outdir': None,
                'allele_format': 'id', 'sample_id': None}
    defaults.update(overrides)
    return argparse.Namespace(**defaults)


@pytest.fixture
def scheme_prefix(tmp_path, monkeypatch):
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    prefix = tmp_path / "scheme"
    (tmp_path / "scheme.name").write_text("")
    (tmp_path / "scheme.comp.b").write_text("x")
    return str(prefix)


@pytest.fixture
def blast_scheme_prefix(tmp_path, monkeypatch):
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    prefix = tmp_path / "scheme"
    (tmp_path / "scheme.nin").write_text("")
    (tmp_path / "scheme.nsq").write_text("")
    (tmp_path / "scheme.fasta").write_text("")
    return str(prefix)


def test_validate_args_requires_some_input_mode(scheme_prefix, tmp_path):
    args = make_args(scheme=scheme_prefix, outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_rejects_both_reads_and_assembly(scheme_prefix, tmp_path):
    r1 = tmp_path / "R1.fastq"
    r2 = tmp_path / "R2.fastq"
    assembly = tmp_path / "assembly.fasta"
    for f in (r1, r2, assembly):
        f.write_text("")

    args = make_args(R1=str(r1), R2=str(r2), assembly=str(assembly), scheme=scheme_prefix, outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_rejects_partial_reads(scheme_prefix, tmp_path):
    r1 = tmp_path / "R1.fastq"
    r1.write_text("")

    args = make_args(R1=str(r1), scheme=scheme_prefix, outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_accepts_reads_only(scheme_prefix, tmp_path):
    r1 = tmp_path / "R1.fastq"
    r2 = tmp_path / "R2.fastq"
    r1.write_text("")
    r2.write_text("")

    args = make_args(R1=str(r1), R2=str(r2), scheme=scheme_prefix, outdir=str(tmp_path))

    assert utils.validate_args(args, DummyParser()) is args


def test_validate_args_accepts_assembly_only(blast_scheme_prefix, tmp_path):
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text("")

    args = make_args(assembly=str(assembly), scheme=blast_scheme_prefix, outdir=str(tmp_path))

    assert utils.validate_args(args, DummyParser()) is args


def test_validate_args_rejects_missing_assembly_file(blast_scheme_prefix, tmp_path):
    args = make_args(assembly=str(tmp_path / "does_not_exist.fasta"), scheme=blast_scheme_prefix, outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_accepts_cds_only(blast_scheme_prefix, tmp_path):
    cds = tmp_path / "cds.fasta"
    cds.write_text("")

    args = make_args(cds=str(cds), scheme=blast_scheme_prefix, outdir=str(tmp_path))

    assert utils.validate_args(args, DummyParser()) is args


def test_validate_args_rejects_missing_cds_file(blast_scheme_prefix, tmp_path):
    args = make_args(cds=str(tmp_path / "does_not_exist.fasta"), scheme=blast_scheme_prefix, outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_rejects_assembly_and_cds(blast_scheme_prefix, tmp_path):
    assembly = tmp_path / "assembly.fasta"
    cds = tmp_path / "cds.fasta"
    assembly.write_text("")
    cds.write_text("")

    args = make_args(assembly=str(assembly), cds=str(cds), scheme=blast_scheme_prefix, outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_accepts_assembly_with_volume_split_blast_db(tmp_path, monkeypatch):
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text("")
    # A large scheme's blast db is split into volumes (scheme.00.nin ...) plus
    # a scheme.nal alias, with no bare scheme.nin/.nsq. This must be accepted.
    (tmp_path / "scheme.00.nin").write_text("")
    (tmp_path / "scheme.00.nsq").write_text("")
    (tmp_path / "scheme.nal").write_text("")
    (tmp_path / "scheme.fasta").write_text("")

    args = make_args(assembly=str(assembly), scheme=str(tmp_path / "scheme"), outdir=str(tmp_path))

    assert utils.validate_args(args, DummyParser()) is args


def test_validate_args_rejects_assembly_without_blast_db(tmp_path, monkeypatch):
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text("")
    # scheme prefix has no blast db files (.nin/.nsq) or companion .fasta
    args = make_args(assembly=str(assembly), scheme=str(tmp_path / "scheme"), outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_rejects_assembly_missing_scheme_fasta(tmp_path, monkeypatch):
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    assembly = tmp_path / "assembly.fasta"
    assembly.write_text("")
    (tmp_path / "scheme.nin").write_text("")
    (tmp_path / "scheme.nsq").write_text("")
    # deliberately no scheme.fasta

    args = make_args(assembly=str(assembly), scheme=str(tmp_path / "scheme"), outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_hash_format_rejects_unhashed_kma_scheme(scheme_prefix, tmp_path):
    r1 = tmp_path / "r1.fastq"; r1.write_text("")
    r2 = tmp_path / "r2.fastq"; r2.write_text("")
    (tmp_path / "scheme.name").write_text("locusA_1\nlocusA_2\n")
    args = make_args(R1=str(r1), R2=str(r2), scheme=scheme_prefix, outdir=str(tmp_path), allele_format='hash')

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_hash_format_accepts_hashed_kma_scheme(scheme_prefix, tmp_path):
    r1 = tmp_path / "r1.fastq"; r1.write_text("")
    r2 = tmp_path / "r2.fastq"; r2.write_text("")
    (tmp_path / "scheme.name").write_text("locusA_1_5d41402abc4b2a76b9719d911017c592\n")
    args = make_args(R1=str(r1), R2=str(r2), scheme=scheme_prefix, outdir=str(tmp_path), allele_format='hash')

    assert utils.validate_args(args, DummyParser()) is args


def test_validate_args_hash_format_checks_blast_scheme_fasta(blast_scheme_prefix, tmp_path):
    cds = tmp_path / "cds.fasta"; cds.write_text("")
    (tmp_path / "scheme.fasta").write_text(">locusA_1\nACGT\n")
    args = make_args(cds=str(cds), scheme=blast_scheme_prefix, outdir=str(tmp_path), allele_format='hash')

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())

    (tmp_path / "scheme.fasta").write_text(">locusA_1_5d41402abc4b2a76b9719d911017c592\nACGT\n")
    assert utils.validate_args(args, DummyParser()) is args


@pytest.mark.parametrize("r1, expected", [
    ("/data/SAMN10130740_R1.fastq.gz", "SAMN10130740"),
    ("SAMN10130740_1.fastq.gz", "SAMN10130740"),
    ("S1_L001_R1_001.fastq.gz", "S1_L001"),
    ("isolate-42.R1.fq", "isolate-42"),
    ("sample.fastq", "sample"),
])
def test_derive_sample_id_from_r1(r1, expected):
    args = make_args(R1=r1, R2="unused")

    assert utils.derive_sample_id(args) == expected


def test_derive_sample_id_from_assembly_and_cds():
    assert utils.derive_sample_id(make_args(assembly="/x/GCA_0042_1.fasta")) == "GCA_0042_1"
    assert utils.derive_sample_id(make_args(cds="iso7_cds.fna.gz")) == "iso7_cds"


def test_derive_sample_id_prefers_explicit_sample_id():
    args = make_args(R1="/data/SAMN1_R1.fastq.gz", R2="x", sample_id="my-sample")

    assert utils.derive_sample_id(args) == "my-sample"


def test_validate_args_rejects_truncated_kma_index(scheme_prefix, tmp_path):
    r1 = tmp_path / "r1.fastq"; r1.write_text("")
    r2 = tmp_path / "r2.fastq"; r2.write_text("")
    (tmp_path / "scheme.name").write_text("locusA_1\n")
    (tmp_path / "scheme.comp.b").write_text("")  # OOM-killed kma_index leaves this 0-byte
    args = make_args(R1=str(r1), R2=str(r2), scheme=scheme_prefix, outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_accepts_locidex_db_for_cds(tmp_path, monkeypatch):
    from conftest import make_locidex_db
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    db = tmp_path / "db"
    make_locidex_db([("locusA_1", "ACGT")], str(db), build_blast=False)
    (db / "blast" / "nucleotide" / "nucleotide.nin").write_text("")
    (db / "blast" / "nucleotide" / "nucleotide.nsq").write_text("")
    cds = tmp_path / "cds.fasta"; cds.write_text("")
    # hash format is the default and needs no prefix-scheme hash check for a locidex db
    args = make_args(cds=str(cds), scheme=str(db), outdir=str(tmp_path), allele_format='hash')

    assert utils.validate_args(args, DummyParser()) is args


def test_validate_args_rejects_locidex_db_without_blast_db(tmp_path, monkeypatch):
    from conftest import make_locidex_db
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    db = tmp_path / "db"
    make_locidex_db([("locusA_1", "ACGT")], str(db), build_blast=False)
    cds = tmp_path / "cds.fasta"; cds.write_text("")
    args = make_args(cds=str(cds), scheme=str(db), outdir=str(tmp_path))

    with pytest.raises(SystemExit):
        utils.validate_args(args, DummyParser())


def test_validate_args_accepts_unindexed_locidex_db_for_reads(tmp_path, monkeypatch):
    from conftest import make_locidex_db
    monkeypatch.setattr(utils.shutil, 'which', lambda name: f'/usr/bin/{name}')
    db = tmp_path / "db"
    make_locidex_db([("locusA_1", "ACGT")], str(db), build_blast=False)
    r1 = tmp_path / "r1.fastq"; r1.write_text("")
    r2 = tmp_path / "r2.fastq"; r2.write_text("")
    # no kma index yet: it's built on first use, so validation only needs kma_index + the FASTA
    args = make_args(R1=str(r1), R2=str(r2), scheme=str(db), outdir=str(tmp_path), allele_format='hash')

    assert utils.validate_args(args, DummyParser()) is args


def test_check_blast_db_version_support(tmp_path, monkeypatch):
    prefix = str(tmp_path / "nucleotide")
    (tmp_path / "nucleotide.nin").write_text("")

    # v4 db: no check needed
    monkeypatch.setattr(utils, 'get_blastn_version', lambda: (2, 5, 0))
    assert utils.check_blast_db_version_support(prefix) is None

    # v5 db with an old blastn: error
    (tmp_path / "nucleotide.ndb").write_text("")
    message = utils.check_blast_db_version_support(prefix)
    assert message is not None and "2.5.0" in message

    # v5 db with a new enough blastn, or an unknown version: fine
    monkeypatch.setattr(utils, 'get_blastn_version', lambda: (2, 17, 0))
    assert utils.check_blast_db_version_support(prefix) is None
    monkeypatch.setattr(utils, 'get_blastn_version', lambda: None)
    assert utils.check_blast_db_version_support(prefix) is None
