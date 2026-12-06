import csv
import json
import re

import pytest

from core_typer import report

FIELDS = ["sample_id", "locus_id", "call_status", "novel_allele_status", "template_length",
          "copy_number", "conflict_positions", "median_conflict_minor_fraction", "conflict_span",
          "multicopy", "multicopy_evidence", "read_depth"]


def write_outdir(path, sample_id="s1", rows=None, minor=None, baseline=50.0):
    path.mkdir(parents=True)
    rows = rows if rows is not None else [
        {"locus_id": "L1", "call_status": "called", "copy_number": "1.0", "conflict_positions": "0", "template_length": "1000", "multicopy": "False", "read_depth": "50"},
        {"locus_id": "L2", "call_status": "divergent", "novel_allele_status": "hashed", "copy_number": "1.1", "conflict_positions": "0", "template_length": "1000", "multicopy": "False", "read_depth": "55"},
        {"locus_id": "L3", "call_status": "divergent", "novel_allele_status": "low_coverage", "copy_number": "2.0", "conflict_positions": "20", "template_length": "1000",
         "median_conflict_minor_fraction": "0.45", "conflict_span": "0.8", "multicopy": "True", "multicopy_evidence": "depth+mixed_bases", "read_depth": "100"},
        {"locus_id": "L4", "call_status": "no_hit", "multicopy": "False"},
    ]
    with open(path / "allele_calls.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, restval="")
        w.writeheader()
        for r in rows:
            w.writerow({"sample_id": sample_id, **r})
    with open(path / "qc.csv", "w") as f:
        f.write(f"num_loci,baseline_read_depth\n{len(rows)},{'' if baseline is None else baseline}\n")
    (path / "run_metadata.json").write_text(json.dumps({"sample_id": sample_id, "input_type": "reads", "scheme": {"path": "/x/scheme_db"}}))
    if minor is not None:
        with open(path / "minor_base_fractions.csv", "w") as f:
            f.write("bin_start,bin_end,positions\n" + "".join(f"{a:.2f},{b:.2f},{n}\n" for a, b, n in minor))
    return path


def test_find_output_dirs_direct_and_one_level_down(tmp_path):
    a = write_outdir(tmp_path / "runs" / "a")
    b = write_outdir(tmp_path / "runs" / "b")
    c = write_outdir(tmp_path / "c")

    assert report.find_output_dirs([str(tmp_path / "runs"), str(c)]) == [str(a), str(b), str(c)]
    with pytest.raises(report.ReportError):
        report.find_output_dirs([str(tmp_path / "missing")])


def test_load_sample_outcomes_and_metrics(tmp_path):
    d = write_outdir(tmp_path / "a", minor=[(0.0, 0.01, 90), (0.05, 0.06, 5), (0.1, 0.11, 4), (0.45, 0.46, 1)])

    s = report.load_sample(str(d))

    assert s["sample_id"] == "s1" and s["input_type"] == "reads" and s["scheme"] == "scheme_db"
    assert s["outcomes"] == {"called": 1, "novel": 1, "low_coverage": 1, "ambiguous_bases": 0, "internal_stop": 0,
                             "other_rejected": 0, "no_hit": 1}
    m = s["metrics"]
    assert m["loci_typed"] == 2
    assert m["typed_fraction"] == pytest.approx(2 / 3)
    assert m["baseline_depth"] == 50.0
    assert m["conflict_loci_fraction"] == pytest.approx(1 / 3)
    assert m["multicopy_loci"] == 1 and m["rejected_novel"] == 1
    assert m["mixed_position_fraction"] == pytest.approx(0.05)
    assert s["copy_numbers"] == [1.0, 1.1, 2.0]
    # only loci with conflicts or a flag become conflict-map points
    assert [p["locus"] for p in s["points"]] == ["L3"]
    assert s["points"][0] == pytest.approx({"locus": "L3", "cn": 2.0, "density": 0.02, "conflicts": 20, "minor": 0.45,
                                            "span": 0.8, "evidence": "depth+mixed_bases", "status": "divergent"})


def test_load_sample_without_read_evidence(tmp_path):
    rows = [{"locus_id": "L1", "call_status": "called", "multicopy": "False"},
            {"locus_id": "L2", "call_status": "no_hit", "multicopy": "False"}]
    d = write_outdir(tmp_path / "a", rows=rows, baseline=None)

    s = report.load_sample(str(d))

    assert s["copy_numbers"] == [] and s["points"] == [] and s["minor_hist"] is None
    assert s["metrics"]["baseline_depth"] is None and s["metrics"]["copy_number_iqr"] is None
    assert s["metrics"]["mixed_position_fraction"] is None


def test_mark_outliers():
    samples = [{"metrics": {"loci_typed": v}} for v in (100, 101, 99, 100, 102, 40)]
    report.mark_outliers(samples)
    assert [s["outliers"] for s in samples] == [{}, {}, {}, {}, {}, {"loci_typed": "low"}]

    few = [{"metrics": {"loci_typed": v}} for v in (100, 40, 101)]
    report.mark_outliers(few)
    assert all(s["outliers"] == {} for s in few)


def test_main_writes_self_contained_html(tmp_path):
    write_outdir(tmp_path / "runs" / "a", sample_id="x</script>y")
    write_outdir(tmp_path / "runs" / "b", sample_id="x</script>y")
    out = tmp_path / "report.html"

    assert report.main([str(tmp_path / "runs"), "-o", str(out), "--title", "My <batch>"]) == 0

    page = out.read_text()
    assert "<title>My &lt;batch&gt;</title>" in page
    assert "http://" not in page and "https://" not in page
    payload = re.search(r'<script id="report-data" type="application/json">(.*?)</script>', page, re.S).group(1)
    data = json.loads(payload)
    # duplicate sample ids are disambiguated by directory name
    assert [s["sample_id"] for s in data["samples"]] == ["x</script>y (a)", "x</script>y (b)"]
