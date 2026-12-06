import gzip
import shutil
import subprocess

import pytest

from core_typer import allele_calling
from core_typer import read_evidence

KMA_INDEX = shutil.which("kma_index")


def rows_for(depths, minor=None, length=None):
    """Matrix rows for a template: (base, [A, C, G, T, N, gap]) with all reads on A,
    except positions in `minor` ({position: fraction}) where that fraction is on C."""
    minor = minor or {}
    rows = []
    for i, depth in enumerate(depths):
        c = round(depth * minor.get(i, 0.0))
        rows.append(("A", [depth - c, c, 0, 0, 0, 0]))
    return rows


def test_parse_kma_matrix(tmp_path):
    path = tmp_path / "out.mat.gz"
    with gzip.open(path, "wt") as f:
        f.write("#t1\nA\t10\t0\t0\t0\t0\t0\n-\t0\t0\t0\t0\t0\t3\nC\t0\t9\t1\t0\t0\t0\n\n#t2\nG\t0\t0\t5\t0\t0\t0\n")

    matrices = read_evidence.parse_kma_matrix(str(path))

    assert list(matrices) == ["t1", "t2"]
    assert matrices["t1"] == [("A", [10, 0, 0, 0, 0, 0]), ("-", [0, 0, 0, 0, 0, 3]), ("C", [0, 9, 1, 0, 0, 0])]


def test_locus_evidence_uniform_single_copy():
    ev = read_evidence.locus_evidence(rows_for([50] * 300))

    assert ev["read_depth"] == 50
    assert ev["min_read_depth"] == 50
    assert ev["low_depth_positions"] == 0
    assert ev["conflict_positions"] == 0
    assert ev["conflict_span"] == 0.0


def test_locus_evidence_counts_interior_conflicts_and_low_depth():
    depths = [50] * 300
    depths[150] = 3                      # low-depth position
    minor = {5: 0.5,                     # within END_TRIM of the start: ignored
             60: 0.45, 240: 0.5,         # interior conflicts
             100: 0.1}                   # below CONFLICT_MIN_MINOR_FRACTION
    ev = read_evidence.locus_evidence(rows_for(depths, minor))

    assert ev["low_depth_positions"] == 1
    assert ev["min_read_depth"] == 3
    assert ev["conflict_positions"] == 2
    assert ev["median_conflict_minor_fraction"] == pytest.approx(0.475, abs=0.01)
    assert ev["conflict_span"] == round((240 - 60 + 1) / 300, 3)


def test_locus_evidence_skips_insertion_rows():
    rows = rows_for([40] * 100)
    rows.insert(50, ("-", [0, 0, 0, 0, 0, 40]))
    ev = read_evidence.locus_evidence(rows)

    assert ev["read_depth"] == 40
    assert ev["conflict_positions"] == 0


def test_duplicate_evidence_rules():
    base = {"copy_number": 1.0, "conflict_density": 0.0, "median_conflict_minor_fraction": 0.0, "conflict_span": 0.0}
    assert read_evidence.duplicate_evidence(base) is None
    assert read_evidence.duplicate_evidence(base | {"copy_number": 2.0}) == "depth"
    assert read_evidence.duplicate_evidence(base | {"copy_number": 1.6}) is None
    assert read_evidence.duplicate_evidence(base | {"copy_number": 1.6}, min_depth_ratio=1.5) == "depth"
    diverged = base | {"conflict_density": 0.02, "median_conflict_minor_fraction": 0.45, "conflict_span": 0.9}
    assert read_evidence.duplicate_evidence(diverged) == "mixed_bases"
    assert read_evidence.duplicate_evidence(diverged | {"copy_number": 2.1}) == "depth+mixed_bases"
    # conflicts confined to a small part of the locus (partial homology), or unbalanced, or at low depth: not flagged
    assert read_evidence.duplicate_evidence(diverged | {"conflict_span": 0.1}) is None
    assert read_evidence.duplicate_evidence(diverged | {"median_conflict_minor_fraction": 0.22}) is None
    assert read_evidence.duplicate_evidence(diverged | {"copy_number": 0.4}) is None


def test_baseline_depth_uses_clean_single_hit_loci():
    evidence = {
        "a": {"read_depth": 100, "conflict_positions": 0, "low_depth_positions": 0},
        "b": {"read_depth": 102, "conflict_positions": 0, "low_depth_positions": 0},
        "c": {"read_depth": 200, "conflict_positions": 0, "low_depth_positions": 0},   # 2 hits: excluded
        "d": {"read_depth": 300, "conflict_positions": 5, "low_depth_positions": 0},   # conflicts: excluded
    }
    calls = [{"locus_id": "a", "num_hits": 1}, {"locus_id": "b", "num_hits": 1},
             {"locus_id": "c", "num_hits": 2}, {"locus_id": "d", "num_hits": 1}]

    assert read_evidence.baseline_depth(evidence, calls) == 101


def test_write_best_templates_fasta_from_scheme_fasta(tmp_path):
    fasta = tmp_path / "scheme.fasta"
    fasta.write_text(">locusA_1\nACGT\nACGT\n>locusA_2\nGGGG\n>locusB_1\nTTTT")
    calls = [{"closest_allele_template": "locusA_2"}, {"closest_allele_template": "locusB_1"},
             {"closest_allele_template": None}]
    out = tmp_path / "best.fasta"

    n = read_evidence.write_best_templates_fasta(calls, str(fasta), None, str(out))

    assert n == 2
    assert out.read_text() == ">locusA_2\nGGGG\n>locusB_1\nTTTT\n"


@pytest.mark.skipif(not KMA_INDEX, reason="kma_index not on PATH")
def test_write_best_templates_fasta_from_kma_index(tmp_path):
    fasta = tmp_path / "src.fasta"
    seqs = {"locusA_1": "ACGT" * 20, "locusA_2": "GGCA" * 20, "locusB_1": "TTGA" * 20}
    fasta.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    subprocess.run(["kma_index", "-i", str(fasta), "-o", str(tmp_path / "db")], check=True, capture_output=True)
    calls = [{"closest_allele_template": "locusA_2"}, {"closest_allele_template": "locusB_1"}]
    out = tmp_path / "best.fasta"

    n = read_evidence.write_best_templates_fasta(calls, str(tmp_path / "missing.fasta"), str(tmp_path / "db"), str(out))

    assert n == 2
    records = dict(zip(out.read_text().split()[0::2], out.read_text().split()[1::2]))
    assert records == {">locusA_2": seqs["locusA_2"], ">locusB_1": seqs["locusB_1"]}


def test_annotate_read_evidence(tmp_path):
    matrix = tmp_path / "pass2.mat.gz"
    with gzip.open(matrix, "wt") as f:
        for name, depth in (("locusA_1", 50), ("locusB_1", 52), ("locusC_1", 104)):
            f.write(f"#{name}\n" + "".join(f"A\t{depth}\t0\t0\t0\t0\t0\n" for _ in range(200)) + "\n")
    calls = [
        allele_calling.choose_best_allele([{"template": f"locus{x}_1", "locus_id": f"locus{x}", "allele_id": "1",
                                            "score": 1, "query_identity": 100.0, "template_coverage": 100.0}])
        for x in "ABC"
    ] + allele_calling.build_complete_allele_calls(["locusD"], {})
    pass2 = {"locusA": [{"template_coverage": 100.0}], "locusB": [{"template_coverage": 99.5}]}

    baseline = read_evidence.annotate_read_evidence(calls, str(matrix), pass2)

    assert baseline == 52  # median of 50, 52, 104 (all clean, single hit)
    a, b, c, d = calls
    assert (a["copy_number"], a["multicopy"], a["consensus_coverage"]) == (0.96, False, 100.0)
    assert b["consensus_coverage"] == 99.5
    assert (c["copy_number"], c["multicopy"], c["multicopy_evidence"]) == (2.0, True, "depth")
    assert (d["copy_number"], d["multicopy"], d["read_depth"]) == (None, False, None)


def test_minor_fraction_histogram():
    rows = rows_for([100] * 200, minor={50: 0.2, 60: 0.2, 70: 0.5, 5: 0.3})  # position 5 is in the trimmed end
    rows[100] = ("A", [5, 0, 0, 0, 0, 0])                                    # below CONFLICT_MIN_DEPTH: skipped
    hist = read_evidence.minor_fraction_histogram({"t1": rows, "t2": rows_for([100] * 200)}, templates={"t1"})

    assert len(hist) == 50
    assert hist[0][:2] == (0.0, 0.01) and hist[-1][:2] == (0.49, 0.5)
    counts = {start: n for start, _, n in hist}
    interior = 200 - 2 * read_evidence.END_TRIM
    assert counts[0.2] == 2
    assert counts[0.49] == 1          # 0.5 goes in the last bin
    assert counts[0.0] == interior - 3 - 1
    assert sum(counts.values()) == interior - 1


def test_write_minor_fraction_histogram(tmp_path):
    path = tmp_path / "minor.csv"
    read_evidence.write_minor_fraction_histogram([(0.0, 0.01, 7), (0.01, 0.02, 0)], str(path))
    assert path.read_text() == "bin_start,bin_end,positions\n0.00,0.01,7\n0.01,0.02,0\n"
