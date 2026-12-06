import csv

from core_typer import allele_calling


def make_kma_result(allele_id, score, template_identity=100.0, query_identity=100.0,
                     template_coverage=100.0, depth=20.0, allele_hash=None):
    template = f"locusA_{allele_id}" if allele_hash is None else f"locusA_{allele_id}_{allele_hash}"
    return {
        "template": template,
        "locus_id": "locusA",
        "allele_id": allele_id,
        "allele_hash": allele_hash,
        "score": score,
        "template_length": 500,
        "template_identity": template_identity,
        "query_identity": query_identity,
        "template_coverage": template_coverage,
        "depth": depth,
    }


def test_choose_best_allele_picks_highest_score():
    kma_results = [
        make_kma_result("1", score=480),
        make_kma_result("2", score=500),
    ]

    best = allele_calling.choose_best_allele(kma_results)

    assert best["allele_id"] == "2"
    assert best["closest_allele_id"] == "2"
    assert best["call_status"] == "called"
    assert best["num_hits"] == 2


def test_choose_best_allele_below_identity_threshold_is_uncalled():
    kma_results = [make_kma_result("1", score=500, query_identity=95.0)]

    best = allele_calling.choose_best_allele(kma_results, min_identity=100.0)

    assert best["allele_id"] == "-"
    assert best["closest_allele_id"] == "1"
    assert best["call_status"] == "divergent"


def test_choose_best_allele_below_coverage_threshold_is_uncalled():
    kma_results = [make_kma_result("1", score=500, template_coverage=90.0)]

    best = allele_calling.choose_best_allele(kma_results, min_coverage=100.0)

    assert best["allele_id"] == "-"
    assert best["closest_allele_id"] == "1"
    assert best["call_status"] == "divergent"


def test_choose_best_allele_uses_query_identity_not_template_identity():
    # Regression test for the CGE-cgMLSTFinder-derived fix: template_identity
    # conflates mismatches with missing coverage into one number, so a locus
    # with partial coverage but a perfect match within the aligned region can
    # have a low template_identity despite query_identity being 100. Calling
    # must gate on query_identity (+ template_coverage separately), not
    # template_identity.
    kma_results = [make_kma_result("1", score=500, template_identity=95.0, query_identity=100.0, template_coverage=100.0)]

    best = allele_calling.choose_best_allele(kma_results, min_identity=100.0, min_coverage=100.0)

    assert best["call_status"] == "called"
    assert best["allele_id"] == "1"


def test_choose_best_allele_highest_score_wins_even_if_uncalled():
    # Matches CGE-style allele calling: the single best-scoring KMA hit is
    # chosen for the locus; if it fails thresholds, the locus is uncalled
    # even if a lower-scoring hit would have passed.
    kma_results = [
        make_kma_result("1", score=500, query_identity=90.0),
        make_kma_result("2", score=400, query_identity=100.0),
    ]

    best = allele_calling.choose_best_allele(kma_results, min_identity=100.0)

    assert best["allele_id"] == "-"
    assert best["closest_allele_id"] == "1"
    assert best["call_status"] == "divergent"
    assert best["score"] == 500


def test_choose_best_allele_propagates_closest_allele_hash():
    kma_results = [make_kma_result("1", score=500, allele_hash="5d41402abc4b2a76b9719d911017c592")]

    best = allele_calling.choose_best_allele(kma_results)

    assert best["closest_allele_hash"] == "5d41402abc4b2a76b9719d911017c592"
    assert best["closest_allele_template"] == "locusA_1_5d41402abc4b2a76b9719d911017c592"
    assert best["novel_allele_hash"] is None


def test_build_complete_allele_calls_fills_missing_loci():
    parsed_kma_result = {
        "locusA": [make_kma_result("1", score=500)],
    }
    locus_ids = ["locusA", "locusB"]

    allele_calls = allele_calling.build_complete_allele_calls(locus_ids, parsed_kma_result)

    assert [c["locus_id"] for c in allele_calls] == ["locusA", "locusB"]
    assert allele_calls[0]["allele_id"] == "1"
    assert allele_calls[0]["call_status"] == "called"
    assert allele_calls[0]["num_hits"] == 1
    assert allele_calls[1]["allele_id"] == "-"
    assert allele_calls[1]["closest_allele_id"] is None
    assert allele_calls[1]["closest_allele_hash"] is None
    assert allele_calls[1]["call_status"] == "no_hit"
    assert allele_calls[1]["num_hits"] == 0
    assert allele_calls[1]["depth"] is None


def test_find_possible_multicopy_loci_flags_loci_with_multiple_hits():
    parsed_kma_result = {
        "locusA": [make_kma_result("1", score=500), make_kma_result("2", score=300, query_identity=97.0)],
        "locusB": [make_kma_result("1", score=400)],
    }

    multicopy_records = allele_calling.find_possible_multicopy_loci(parsed_kma_result)

    assert [r["locus_id"] for r in multicopy_records] == ["locusA", "locusA"]
    assert [r["allele_id"] for r in multicopy_records] == ["1", "2"]
    assert multicopy_records[0]["score"] == 500
    assert multicopy_records[1]["query_identity"] == 97.0


def test_build_complete_allele_calls_does_not_mutate_input_records():
    # Regression: choose_best_allele must not annotate/overwrite the caller's
    # parsed records in place. A divergent best hit (allele_id -> "-") that is
    # also multi-copy would otherwise show "-" instead of its real allele id in
    # the possible_multicopy_loci report, which runs off the same dicts.
    parsed_kma_result = {
        "locusA": [
            make_kma_result("5", score=900, query_identity=98.0),
            make_kma_result("9", score=500, query_identity=95.0),
        ],
    }

    allele_calls = allele_calling.build_complete_allele_calls(["locusA"], parsed_kma_result)
    multicopy_records = allele_calling.find_possible_multicopy_loci(parsed_kma_result)

    assert allele_calls[0]["call_status"] == "divergent"
    assert allele_calls[0]["allele_id"] == "-"
    assert allele_calls[0]["closest_allele_id"] == "5"
    # The best hit keeps its real allele_id in the multicopy report.
    assert [r["allele_id"] for r in multicopy_records] == ["5", "9"]
    # And the original record was left untouched (no injected keys).
    assert parsed_kma_result["locusA"][0]["allele_id"] == "5"
    assert "closest_allele_id" not in parsed_kma_result["locusA"][0]


def test_find_possible_multicopy_loci_empty_when_no_locus_has_multiple_hits():
    parsed_kma_result = {
        "locusA": [make_kma_result("1", score=500)],
        "locusB": [make_kma_result("1", score=400)],
    }

    multicopy_records = allele_calling.find_possible_multicopy_loci(parsed_kma_result)

    assert multicopy_records == []


def test_find_possible_multicopy_loci_ignores_shallow_secondary_hit():
    # A deep primary hit with a shallow secondary hit (a few stray reads on a
    # near-identical allele of the same single-copy locus) is NOT multi-copy.
    parsed_kma_result = {
        "locusA": [
            make_kma_result("1", score=500, depth=100.0),
            make_kma_result("2", score=300, query_identity=97.0, depth=1.5),
        ],
    }

    multicopy_records = allele_calling.find_possible_multicopy_loci(parsed_kma_result)

    assert multicopy_records == []


def test_find_possible_multicopy_loci_keeps_substantial_secondary_hit():
    # A secondary hit at comparable depth (a genuine second copy) IS reported.
    parsed_kma_result = {
        "locusA": [
            make_kma_result("1", score=500, depth=100.0),
            make_kma_result("2", score=300, query_identity=97.0, depth=60.0),
        ],
    }

    multicopy_records = allele_calling.find_possible_multicopy_loci(parsed_kma_result)

    assert [r["allele_id"] for r in multicopy_records] == ["1", "2"]


def test_find_possible_multicopy_loci_depth_ratio_is_tunable():
    parsed_kma_result = {
        "locusA": [
            make_kma_result("1", score=500, depth=100.0),
            make_kma_result("2", score=300, query_identity=97.0, depth=12.0),
        ],
    }

    # 12/100 = 0.12: below the 0.15 default (not flagged), above a 0.10 ratio.
    assert allele_calling.find_possible_multicopy_loci(parsed_kma_result) == []
    flagged = allele_calling.find_possible_multicopy_loci(parsed_kma_result, min_depth_ratio=0.10)
    assert [r["allele_id"] for r in flagged] == ["1", "2"]


def test_find_possible_multicopy_loci_without_depth_flags_all_multihit_loci():
    # Assembly/blast hits carry no depth (None) and are pre-deduped to distinct
    # genomic regions, so the ratio test does not apply and any locus with more
    # than one hit is reported.
    parsed_kma_result = {
        "locusA": [
            make_kma_result("1", score=500, depth=None),
            make_kma_result("2", score=300, query_identity=97.0, depth=None),
        ],
    }

    multicopy_records = allele_calling.find_possible_multicopy_loci(parsed_kma_result)

    assert [r["allele_id"] for r in multicopy_records] == ["1", "2"]


def test_annotate_multiple_hit_loci_flags_loci_with_several_hits():
    parsed = {
        "locusA": [make_kma_result("1", score=500, depth=None), make_kma_result("2", score=300, depth=None)],
        "locusB": [make_kma_result("1", score=500, depth=None) | {"locus_id": "locusB"}],
    }
    calls = allele_calling.build_complete_allele_calls(["locusA", "locusB"], parsed)

    assert allele_calling.annotate_multiple_hit_loci(calls, parsed) == 1
    assert (calls[0]["multicopy"], calls[0]["multicopy_evidence"]) == (True, "multiple_hits")
    assert (calls[1]["multicopy"], calls[1]["multicopy_evidence"]) == (False, None)


def test_extract_novel_alleles_rejects_internal_stop():
    allele_calls = [
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=100.0)], min_identity=100.0,
        ),
    ]
    novel = allele_calling.extract_novel_alleles(allele_calls, {"locusA_1": "ATGTAAGCTTAA"})

    assert novel == []
    assert allele_calls[0]["novel_allele_status"] == allele_calling.NOVEL_INTERNAL_STOP
    assert allele_calls[0]["internal_stops"] == 1


def test_extract_novel_alleles_judges_coverage_on_second_pass():
    # first-pass coverage is partial (reads split across alleles); the
    # second pass covers the whole template, so the locus qualifies
    split = allele_calling.choose_best_allele(
        [make_kma_result("1", score=500, query_identity=98.0, template_coverage=90.0)], min_identity=100.0,
    )
    split["consensus_coverage"] = 100.0
    # and the reverse: full first-pass coverage doesn't rescue an incomplete second pass
    incomplete = allele_calling.choose_best_allele(
        [make_kma_result("2", score=500, query_identity=98.0, template_coverage=100.0)], min_identity=100.0,
    )
    incomplete["consensus_coverage"] = 95.0
    calls = [split, incomplete]

    allele_calling.extract_novel_alleles(calls, {"locusA_1": "ATGGCTTAA", "locusA_2": "ATGGCTTAA"})

    assert split["novel_allele_status"] == allele_calling.NOVEL_HASHED
    assert incomplete["novel_allele_status"] == allele_calling.NOVEL_LOW_COVERAGE


def test_is_clean_sequence():
    assert allele_calling.is_clean_sequence("ACGTACGT") is True
    assert allele_calling.is_clean_sequence("ACGTNACGT") is False
    assert allele_calling.is_clean_sequence("acgtacgt") is False


def test_hash_sequence_matches_known_md5():
    assert allele_calling.hash_sequence("hello") == "5d41402abc4b2a76b9719d911017c592"


def test_extract_novel_alleles_finds_divergent_full_coverage_clean_consensus():
    allele_calls = [
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=100.0)],
            min_identity=100.0,
        ),
    ]
    consensus_by_template = {"locusA_1": "ACGTACGT"}

    novel_alleles = allele_calling.extract_novel_alleles(allele_calls, consensus_by_template)

    assert len(novel_alleles) == 1
    assert novel_alleles[0]["locus_id"] == "locusA"
    assert novel_alleles[0]["sequence"] == "ACGTACGT"
    assert novel_alleles[0]["hash"] == allele_calling.hash_sequence("ACGTACGT")
    assert allele_calls[0]["novel_allele_hash"] == novel_alleles[0]["hash"]
    assert allele_calls[0]["novel_allele_status"] == allele_calling.NOVEL_HASHED
    assert allele_calls[0]["observed_sequence"] == "ACGTACGT"
    assert allele_calls[0]["observed_length"] == 8
    assert allele_calls[0]["ambiguous_bases"] == 0


def test_extract_novel_alleles_looks_up_consensus_by_full_template_name():
    # Regression test: for schemes prepared with allele hashing, kma's -ef
    # fsa output is keyed by the *full* template name including the hash
    # suffix (e.g. "locusA_1_<md5>"), not a "<locus_id>_<allele_id>"
    # reconstruction - the lookup must use closest_allele_template as-is.
    allele_calls = [
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=100.0,
                              allele_hash="5d41402abc4b2a76b9719d911017c592")],
            min_identity=100.0,
        ),
    ]
    consensus_by_template = {"locusA_1_5d41402abc4b2a76b9719d911017c592": "ACGTACGT"}

    novel_alleles = allele_calling.extract_novel_alleles(allele_calls, consensus_by_template)

    assert len(novel_alleles) == 1
    assert novel_alleles[0]["sequence"] == "ACGTACGT"


def test_extract_novel_alleles_skips_called_loci():
    allele_calls = [allele_calling.choose_best_allele([make_kma_result("1", score=500)])]
    consensus_by_template = {"locusA_1": "ACGTACGT"}

    novel_alleles = allele_calling.extract_novel_alleles(allele_calls, consensus_by_template)

    assert novel_alleles == []
    assert allele_calls[0]["novel_allele_hash"] is None
    assert allele_calls[0]["novel_allele_status"] is None


def test_extract_novel_alleles_skips_partial_coverage():
    allele_calls = [
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=90.0)],
            min_identity=100.0,
        ),
    ]
    consensus_by_template = {"locusA_1": "ACGTACGT"}

    novel_alleles = allele_calling.extract_novel_alleles(allele_calls, consensus_by_template)

    assert novel_alleles == []
    assert allele_calls[0]["novel_allele_status"] == allele_calling.NOVEL_LOW_COVERAGE
    assert allele_calls[0]["observed_sequence"] is None


def test_extract_novel_alleles_skips_ambiguous_consensus():
    allele_calls = [
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=100.0)],
            min_identity=100.0,
        ),
    ]
    consensus_by_template = {"locusA_1": "ACGTNACGT"}

    novel_alleles = allele_calling.extract_novel_alleles(allele_calls, consensus_by_template)

    assert novel_alleles == []
    assert allele_calls[0]["novel_allele_status"] == allele_calling.NOVEL_AMBIGUOUS
    assert allele_calls[0]["observed_sequence"] == "ACGTNACGT"   # kept for rejected_novel_alleles.fsa
    assert allele_calls[0]["ambiguous_bases"] == 1


def test_extract_novel_alleles_skips_missing_consensus():
    allele_calls = [
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=100.0)],
            min_identity=100.0,
        ),
    ]

    novel_alleles = allele_calling.extract_novel_alleles(allele_calls, consensus_by_template={})

    assert novel_alleles == []
    assert allele_calls[0]["novel_allele_status"] == allele_calling.NOVEL_NO_SEQUENCE


def make_extracted_reads_calls():
    allele_calls = [
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=100.0, allele_hash="abc")],
            min_identity=100.0,
        ),
        allele_calling.choose_best_allele(
            [make_kma_result("1", score=500, query_identity=98.0, template_coverage=100.0)
             | {"locus_id": "locusB", "template": "locusB_1"}],
            min_identity=100.0,
        ),
    ]
    allele_calling.extract_novel_alleles(allele_calls, {"locusA_1_abc": "ATGGCTTAA", "locusB_1": "ATGNCTTAA"})
    return allele_calls


def test_write_novel_alleles(tmp_path):
    allele_calls = make_extracted_reads_calls()
    novel_alleles_path = tmp_path / "novel_alleles.fsa"

    num_written = allele_calling.write_novel_alleles(allele_calls, str(novel_alleles_path), sample_id="s1")

    assert num_written == 1
    header, sequence = novel_alleles_path.read_text().splitlines()
    novel_hash = allele_calling.hash_sequence("ATGGCTTAA")
    assert header.startswith(f">locusA|{novel_hash} ")
    for attribute in ("sample_id=s1", "closest_allele_id=1", "closest_allele_hash=abc", "query_identity=98",
                      "template_coverage=100", "length=9", "internal_stops=0", "ambiguous_bases=0"):
        assert attribute in header.split()
    assert "status=" not in header
    assert sequence == "ATGGCTTAA"


def test_write_rejected_novel_alleles(tmp_path):
    allele_calls = make_extracted_reads_calls()
    rejected_path = tmp_path / "rejected_novel_alleles.fsa"

    num_written = allele_calling.write_rejected_novel_alleles(allele_calls, str(rejected_path), sample_id="s1")

    assert num_written == 1
    header, sequence = rejected_path.read_text().splitlines()
    assert header.startswith(f">locusB|{allele_calling.hash_sequence('ATGNCTTAA')} ")
    assert "status=ambiguous_bases" in header.split()
    assert sequence == "ATGNCTTAA"


HASH_A = "5d41402abc4b2a76b9719d911017c592"
HASH_NOVEL = "7d793037a0760186574b0282f2f435e7"


def make_profile_calls():
    return [
        {"locus_id": "locusA", "call_status": "called", "allele_id": "1",
         "closest_allele_hash": HASH_A, "novel_allele_hash": None},
        {"locus_id": "locusB", "call_status": "divergent", "allele_id": "-",
         "closest_allele_hash": "0" * 32, "novel_allele_hash": HASH_NOVEL},
        {"locus_id": "locusC", "call_status": "divergent", "allele_id": "-",
         "closest_allele_hash": "1" * 32, "novel_allele_hash": None},
        {"locus_id": "locusD", "call_status": "no_hit", "allele_id": "-",
         "closest_allele_hash": None, "novel_allele_hash": None},
    ]


def test_profile_allele_hash_format():
    calls = make_profile_calls()

    values = [allele_calling.profile_allele(call, "hash") for call in calls]

    # called -> catalogued hash; divergent+novel -> novel hash; else "-"
    assert values == [HASH_A, HASH_NOVEL, "-", "-"]


def test_profile_allele_id_format():
    calls = make_profile_calls()

    values = [allele_calling.profile_allele(call, "id") for call in calls]

    assert values == ["1", "-", "-", "-"]


def test_profile_allele_hash_format_called_without_hash_is_missing():
    call = {"locus_id": "locusA", "call_status": "called", "allele_id": "1",
            "closest_allele_hash": None, "novel_allele_hash": None}

    assert allele_calling.profile_allele(call, "hash") == "-"


def test_profile_allele_rejects_unknown_format():
    import pytest
    with pytest.raises(ValueError):
        allele_calling.profile_allele(make_profile_calls()[0], "wide")


def test_write_allele_profile_tall_hash_default(tmp_path):
    profile_path = tmp_path / "allele_profile.csv"

    allele_calling.write_allele_profile(make_profile_calls(), str(profile_path), "sample1")

    with open(profile_path) as f:
        rows = list(csv.reader(f))

    assert rows == [
        ["sample_id", "locus_id", "allele"],
        ["sample1", "locusA", HASH_A],
        ["sample1", "locusB", HASH_NOVEL],
        ["sample1", "locusC", "-"],
        ["sample1", "locusD", "-"],
    ]


def test_write_allele_profile_tall_id_format(tmp_path):
    profile_path = tmp_path / "allele_profile.csv"

    allele_calling.write_allele_profile(make_profile_calls(), str(profile_path), "sample1", allele_format="id")

    with open(profile_path) as f:
        rows = list(csv.DictReader(f))

    assert [(r["sample_id"], r["locus_id"], r["allele"]) for r in rows] == [
        ("sample1", "locusA", "1"),
        ("sample1", "locusB", "-"),
        ("sample1", "locusC", "-"),
        ("sample1", "locusD", "-"),
    ]


def test_write_allele_calls_includes_all_records(tmp_path):
    allele_calls = [
        allele_calling.choose_best_allele([make_kma_result("1", score=500, allele_hash="5d41402abc4b2a76b9719d911017c592")]),
        {
            "locus_id": "locusB", "allele_id": "-", "closest_allele_id": None, "closest_allele_hash": None,
            "novel_allele_hash": None, "num_hits": 0, "call_status": "no_hit", "score": None, "template_length": None,
            "template_identity": None, "query_identity": None, "template_coverage": None, "depth": None,
        },
    ]
    calls_path = tmp_path / "allele_calls.csv"

    allele_calling.write_allele_calls(str(calls_path), allele_calls)

    with open(calls_path) as f:
        rows = list(csv.DictReader(f))

    assert len(rows) == 2
    assert rows[0]["locus_id"] == "locusA"
    assert rows[0]["call_status"] == "called"
    assert rows[0]["closest_allele_id"] == "1"
    assert rows[0]["closest_allele_hash"] == "5d41402abc4b2a76b9719d911017c592"
    assert rows[0]["query_identity"] == "100.0"
    assert rows[0]["num_hits"] == "1"
    assert list(rows[0]) == allele_calling.ALLELE_CALLS_FIELDNAMES
    assert rows[1]["locus_id"] == "locusB"
    assert rows[1]["allele_id"] == "-"
    assert rows[1]["call_status"] == "no_hit"
    assert rows[1]["closest_allele_id"] == ""
    assert rows[1]["num_hits"] == "0"


def test_hash_sequence_matches_locidex_normalization():
    import hashlib
    # locidex hashes str(seq).lower().replace('-', '')
    expected = hashlib.md5("atgaaacgctaa".encode()).hexdigest()

    assert allele_calling.hash_sequence("ATGAAACGCTAA") == expected
    assert allele_calling.hash_sequence("atgaaacgctaa") == expected
    assert allele_calling.hash_sequence("ATG-AAA-CGC-TAA\n") == expected


def test_hash_sequence_known_locidex_db_value():
    # SALM_1 allele 1 from the locidex wgMLST Salmonella db (locidex.txt):
    # its dna_seq_hash column is b4274ef4437fc70e7f10ae7774848885
    seq = ("ATGAACGAATTTAAGAGGTGTATACGCGTGTTCAGTCACTCTCCCTTTAAAGTCCGGTTAATGCTGCTCTCTATGTTGTG"
           "CGATATGATCAACGGCAAACCGGAGCAGGATAACCCTTCCACGAAATAA")

    assert allele_calling.hash_sequence(seq) == "b4274ef4437fc70e7f10ae7774848885"


# ---- assembly-mode novel alleles

def _rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


TEMPLATE = "ATGGCTGCAAAACGTGGCTAA"  # 21 bp, no internal stops
NOVEL = "ATGGCTGCAAAGCGTGGCTAA"     # one SNP vs TEMPLATE


def make_blast_call(qstart, qend, sstart, send, slen=21, query_identity=95.0, template_coverage=100.0,
                    call_status="divergent", query_seqid="q1"):
    return {
        "locus_id": "locusA", "call_status": call_status, "allele_id": "-",
        "query_seqid": query_seqid, "query_start": qstart, "query_end": qend,
        "subject_start": sstart, "subject_end": send, "template_length": slen,
        "query_identity": query_identity, "template_coverage": template_coverage,
        "novel_allele_hash": None,
    }


def test_template_extent_on_query_plus_and_minus():
    # template 1..21 aligned to query 11..31 -> no overhang
    assert allele_calling.template_extent_on_query(make_blast_call(11, 31, 1, 21)) == (11, 31, False)
    # only template 3..20 aligned at query 13..30 -> extend 2 left, 1 right
    assert allele_calling.template_extent_on_query(make_blast_call(13, 30, 3, 20)) == (11, 31, False)
    # minus strand: template 20..3 aligned to query 12..29 -> extend by (21-20)=1 left, (3-1)=2 right
    assert allele_calling.template_extent_on_query(make_blast_call(12, 29, 20, 3)) == (11, 31, True)


def test_observed_assembly_allele_from_query_cds():
    query = "GGGGGGGGGG" + NOVEL + "CCCCC"
    hit = make_blast_call(13, 30, 3, 20)  # partial alignment; ends recovered by projection

    assert allele_calling.observed_assembly_allele(hit, query) == NOVEL


def test_observed_assembly_allele_reverse_strand_query():
    query = "GGGGG" + _rc(NOVEL) + "TTTTTTTTTT"
    hit = make_blast_call(6, 26, 21, 1)

    assert allele_calling.observed_assembly_allele(hit, query) == NOVEL


def test_observed_assembly_allele_projects_past_cds_onto_contig():
    # The predicted CDS starts 3 bp into the allele (different start call),
    # so the template's first 3 bp are off the CDS but present on the contig.
    contig = "AAAAAAAAAA" + NOVEL + "AAAAAAAAAA"
    cds = NOVEL[3:]                  # contig positions 14..31
    location = ("contig1", 14, 31, 1)
    hit = make_blast_call(1, 18, 4, 21)

    assert allele_calling.observed_assembly_allele(hit, cds) is None
    assert allele_calling.observed_assembly_allele(hit, cds, location, contig) == NOVEL


def test_observed_assembly_allele_minus_strand_cds_on_contig():
    contig = "TTTTT" + _rc(NOVEL) + "TTTTT"   # allele on the contig's minus strand, positions 6..26
    cds = NOVEL[:-3]                          # CDS on minus strand, missing the allele's last 3 bp
    location = ("contig1", 9, 26, -1)
    hit = make_blast_call(1, 18, 1, 18)

    assert allele_calling.observed_assembly_allele(hit, cds, location, contig) == NOVEL


def test_observed_assembly_allele_off_contig_end_is_none():
    contig = NOVEL[2:]
    location = ("contig1", 1, 19, 1)
    hit = make_blast_call(1, 19, 3, 21)

    assert allele_calling.observed_assembly_allele(hit, contig, location, contig) is None


def test_count_internal_stops():
    assert allele_calling.count_internal_stops("ATGGCTTAA") == 0     # terminal stop only
    assert allele_calling.count_internal_stops("ATGTAAGCTTAA") == 1
    assert allele_calling.count_internal_stops("atgtgagcttaa") == 1  # case-insensitive


def test_extract_assembly_novel_alleles_hashes_observed_sequence():
    query = "GGGGGGGGGG" + NOVEL + "CCCCC"
    calls = [make_blast_call(13, 30, 3, 20)]

    novel = allele_calling.extract_assembly_novel_alleles(calls, {"q1": query})

    assert novel == [{"locus_id": "locusA", "hash": allele_calling.hash_sequence(NOVEL), "sequence": NOVEL}]
    assert calls[0]["novel_allele_hash"] == allele_calling.hash_sequence(NOVEL)
    assert calls[0]["novel_allele_status"] == allele_calling.NOVEL_HASHED
    # location on the CDS (no contig given), template extended from 13..30 to 11..31
    assert (calls[0]["source_seqid"], calls[0]["source_start"], calls[0]["source_end"], calls[0]["source_strand"]) == ("q1", 11, 31, "+")


def test_extract_assembly_novel_alleles_filters():
    query = "GGGGGGGGGG" + NOVEL + "CCCCC"
    with_stop = "GGGGGGGGGG" + "ATGTAACGTAAAGCTGGCTAA" + "CCCCC"
    with_n = "GGGGGGGGGG" + "ATGGCTGCAAANCGTGGCTAA" + "CCCCC"
    calls = [
        make_blast_call(11, 31, 1, 21, query_identity=79.0),           # too divergent
        make_blast_call(11, 31, 1, 21, template_coverage=79.0),        # too little of the template
        make_blast_call(11, 31, 1, 21, call_status="called"),          # already called
        make_blast_call(11, 31, 1, 21, query_seqid="stop"),            # internal stop
        make_blast_call(11, 31, 1, 21, query_seqid="amb"),             # ambiguous base
        make_blast_call(11, 31, 1, 21, query_seqid="missing"),         # unknown query
        make_blast_call(1, 21, 1, 21, query_seqid="q1") | {"query_start": 20, "query_end": 40},  # runs off the CDS
    ]

    novel = allele_calling.extract_assembly_novel_alleles(calls, {"q1": query, "stop": with_stop, "amb": with_n})

    assert novel == []
    assert all(call["novel_allele_hash"] is None for call in calls)
    assert [call.get("novel_allele_status") for call in calls] == [
        allele_calling.NOVEL_LOW_IDENTITY,
        allele_calling.NOVEL_LOW_COVERAGE,
        None,
        allele_calling.NOVEL_INTERNAL_STOP,
        allele_calling.NOVEL_AMBIGUOUS,
        allele_calling.NOVEL_NO_SEQUENCE,
        allele_calling.NOVEL_INCOMPLETE,
    ]
    assert calls[3]["internal_stops"] == 1
    assert calls[3]["observed_sequence"] == "ATGTAACGTAAAGCTGGCTAA"
    assert calls[2]["source_seqid"] == "q1"   # called loci get a location too


def test_extract_assembly_novel_alleles_reports_contig_location():
    contig = "TTTTT" + _rc(NOVEL) + "TTTTT"   # allele on the contig's minus strand, positions 6..26
    cds = NOVEL[:-3]
    calls = [make_blast_call(1, 18, 1, 18, query_seqid="cds1")]

    allele_calling.extract_assembly_novel_alleles(
        calls, {"cds1": cds}, cds_locations={"cds1": ("contig1", 9, 26, -1)}, contig_sequences={"contig1": contig},
    )

    assert (calls[0]["source_seqid"], calls[0]["source_start"], calls[0]["source_end"], calls[0]["source_strand"]) == ("contig1", 6, 26, "-")
    assert calls[0]["observed_sequence"] == NOVEL
