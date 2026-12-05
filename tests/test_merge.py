import csv
import io
import subprocess
import sys

import pytest

from core_typer import merge


def write_tall(path, rows):
    with open(path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(["sample_id", "locus_id", "allele"])
        writer.writerows(rows)
    return str(path)


def read_wide(text):
    return list(csv.reader(io.StringIO(text), delimiter='\t'))


def test_merge_same_locus_set(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1"), ("s1", "L2", "-")])
    b = write_tall(tmp_path / "b.csv", [("s2", "L1", "h3"), ("s2", "L2", "h4")])
    out = io.StringIO()

    num_samples, num_loci = merge.merge_profiles([a, b], out)

    assert (num_samples, num_loci) == (2, 2)
    assert read_wide(out.getvalue()) == [
        ["sample_id", "L1", "L2"],
        ["s1", "h1", "-"],
        ["s2", "h3", "h4"],
    ]


def test_merge_takes_union_of_loci_and_fills_missing(tmp_path):
    # wgMLST-style: each sample reports a different accessory locus
    a = write_tall(tmp_path / "a.csv", [("s1", "core1", "h1"), ("s1", "acc_a", "h2")])
    b = write_tall(tmp_path / "b.csv", [("s2", "core1", "h1"), ("s2", "acc_b", "h5")])
    out = io.StringIO()

    merge.merge_profiles([a, b], out)

    assert read_wide(out.getvalue()) == [
        ["sample_id", "core1", "acc_a", "acc_b"],
        ["s1", "h1", "h2", "-"],
        ["s2", "h1", "-", "h5"],
    ]


def test_merge_blank_allele_written_as_missing(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "")])
    out = io.StringIO()

    merge.merge_profiles([a], out)

    assert read_wide(out.getvalue())[1] == ["s1", "-"]


def test_merge_file_with_multiple_samples(tmp_path):
    # an already-concatenated tall file is fine
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1"), ("s2", "L1", "h2"), ("s2", "L2", "h3")])
    out = io.StringIO()

    merge.merge_profiles([a], out)

    assert read_wide(out.getvalue()) == [
        ["sample_id", "L1", "L2"],
        ["s1", "h1", "-"],
        ["s2", "h2", "h3"],
    ]


def test_merge_loci_list_fixes_columns(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1"), ("s1", "L2", "h2"), ("s1", "L3", "h3")])
    out = io.StringIO()

    num_samples, num_loci = merge.merge_profiles([a], out, loci=["L3", "L1", "L9"])

    assert num_loci == 3
    assert read_wide(out.getvalue()) == [
        ["sample_id", "L3", "L1", "L9"],
        ["s1", "h3", "h1", "-"],
    ]


def test_merge_rejects_sample_split_across_files(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1")])
    b = write_tall(tmp_path / "b.csv", [("s1", "L2", "h2")])

    with pytest.raises(merge.MergeError, match="more than one input"):
        merge.merge_profiles([a, b], io.StringIO())


def test_merge_rejects_duplicate_sample_locus(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1"), ("s1", "L1", "h2")])

    with pytest.raises(merge.MergeError, match="duplicate"):
        merge.merge_profiles([a], io.StringIO())


def test_merge_rejects_non_tall_input(tmp_path):
    bad = tmp_path / "wide.csv"
    bad.write_text("L1,L2\n1,2\n")

    with pytest.raises(merge.MergeError, match="missing column"):
        merge.merge_profiles([str(bad)], io.StringIO())


def test_merge_validates_before_writing_anything(tmp_path):
    good = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1")])
    bad = write_tall(tmp_path / "b.csv", [("s2", "L1", "h1"), ("s2", "L1", "h2")])
    out = io.StringIO()

    with pytest.raises(merge.MergeError):
        merge.merge_profiles([good, bad], out)

    assert out.getvalue() == ""


def test_read_list_file_skips_blanks_and_comments(tmp_path):
    p = tmp_path / "list.txt"
    p.write_text("# header\na.csv\n\n  b.csv  \n")

    assert merge.read_list_file(str(p)) == ["a.csv", "b.csv"]


def test_cli_subcommand_with_input_list(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1")])
    b = write_tall(tmp_path / "b.csv", [("s2", "L2", "h2")])
    input_list = tmp_path / "inputs.txt"
    input_list.write_text(f"{b}\n")
    output = tmp_path / "merged.tsv"

    subprocess.run(
        [sys.executable, "-m", "core_typer", "merge", a, "--input-list", str(input_list), "-o", str(output)],
        check=True, capture_output=True, text=True,
    )

    assert read_wide(output.read_text()) == [
        ["sample_id", "L1", "L2"],
        ["s1", "h1", "-"],
        ["s2", "-", "h2"],
    ]


def test_cli_exits_nonzero_on_error(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1"), ("s1", "L1", "h1")])

    result = subprocess.run(
        [sys.executable, "-m", "core_typer", "merge", a, "-o", str(tmp_path / "out.tsv")],
        capture_output=True, text=True,
    )

    assert result.returncode == 1
    assert "duplicate" in result.stderr


def test_cli_loci_file_header_line_skipped(tmp_path):
    a = write_tall(tmp_path / "a.csv", [("s1", "L1", "h1"), ("s1", "L2", "h2")])
    loci = tmp_path / "cgmlst.loci.txt"
    loci.write_text("locus_name\nL2\n")  # locidex db cgmlst.loci.txt format
    output = tmp_path / "merged.tsv"

    subprocess.run(
        [sys.executable, "-m", "core_typer", "merge", a, "--loci", str(loci), "-o", str(output)],
        check=True, capture_output=True, text=True,
    )

    assert read_wide(output.read_text()) == [["sample_id", "L2"], ["s1", "h2"]]
