import csv
import hashlib
import logging

logger = logging.getLogger(__name__)

CLEAN_BASES = {"A", "C", "G", "T"}


def choose_best_allele(kma_results, min_identity=100.0, min_coverage=100.0):
    """
    Given a list of kma results for a specific locus, choose the best allele.
    Best allele is chosen based on score. If multiple alleles have the same
    score, the first allele is chosen.

    The identity check uses query_identity (mismatches within the aligned
    region), not template_identity (which conflates mismatches with missing
    coverage into one number). This matches CGE cgMLSTFinder's approach and
    keeps "diverged from the closest allele" and "gene only partially
    assembled" distinguishable via query_identity vs. template_coverage.

    The returned record is always annotated with:
      - closest_allele_id / closest_allele_hash: the allele id (and, for
        schemes prepared with allele hashing, md5 hash) of the best-scoring
        hit, kept even when it doesn't meet the thresholds, so the nearest
        known allele isn't lost
      - call_status: "called" if the best hit meets min_identity and
        min_coverage, otherwise "divergent"
      - allele_id: the called allele id if call_status is "called", else "-"
      - num_hits: total number of candidate templates kma reported for
        this locus. A genuine second (or third...) copy of a locus, if
        divergent enough from the first, can make kma report more than one
        hit here - evidence of a possible multi-copy locus that this
        function would otherwise silently discard by keeping only the best
        hit. See find_possible_multicopy_loci().

    :param kma_results: The kma results for a specific locus
    :type kma_results: list[dict]
    :param min_identity: The minimum identity required to call an allele
    :type min_identity: float
    :param min_coverage: The minimum coverage required to call an allele
    :type min_coverage: float
    :return: The best allele
    :rtype: dict
    """
    best_allele = kma_results[0]
    for kma_result in kma_results[1:]:
        if kma_result["score"] > best_allele["score"]:
            best_allele = kma_result

    # Copy before annotating: the chosen record is still a reference to a
    # dict inside the caller's parsed_kma_result, which find_possible_multicopy_loci
    # reads afterwards. Mutating it in place (e.g. allele_id -> "-" for a
    # divergent call) would otherwise corrupt that record in the multicopy report.
    best_allele = dict(best_allele)

    best_allele["closest_allele_id"] = best_allele["allele_id"]
    best_allele["closest_allele_hash"] = best_allele.get("allele_hash")
    # The original, un-split KMA template name (e.g. "locusA_1" or, for
    # hash-prepared schemes, "locusA_1_<md5>") - needed as-is to look the
    # locus up in the kma "-ef" consensus (.fsa) output, which is keyed by
    # the exact template string, hash suffix included.
    best_allele["closest_allele_template"] = best_allele.get("template")
    best_allele["novel_allele_hash"] = None
    best_allele["num_hits"] = len(kma_results)
    if best_allele["query_identity"] >= min_identity and best_allele["template_coverage"] >= min_coverage:
        best_allele["call_status"] = "called"
    else:
        best_allele["call_status"] = "divergent"
        best_allele["allele_id"] = "-"

    return best_allele


def build_complete_allele_calls(locus_ids, parsed_kma_result, min_identity=100.0, min_coverage=100.0):
    """
    Build one allele call record per locus in the scheme, in scheme order.
    Loci with no KMA hits at all (not just below-threshold hits) get a
    placeholder record with call_status "no_hit", allele_id "-", and other
    fields set to None.

    :param locus_ids: All locus ids in the scheme, in scheme order
    :type locus_ids: list[str]
    :param parsed_kma_result: The kma results, indexed by locus_id
    :type parsed_kma_result: dict[str, list[dict]]
    :param min_identity: The minimum identity required to call an allele
    :type min_identity: float
    :param min_coverage: The minimum coverage required to call an allele
    :type min_coverage: float
    :return: One allele call record per locus, in scheme order
    :rtype: list[dict]
    """
    allele_calls = []
    for locus_id in locus_ids:
        if locus_id in parsed_kma_result:
            best_allele = choose_best_allele(parsed_kma_result[locus_id], min_identity=min_identity, min_coverage=min_coverage)
        else:
            best_allele = {
                "locus_id": locus_id,
                "allele_id": "-",
                "closest_allele_id": None,
                "closest_allele_hash": None,
                "closest_allele_template": None,
                "novel_allele_hash": None,
                "num_hits": 0,
                "call_status": "no_hit",
                "score": None,
                "template_length": None,
                "template_identity": None,
                "template_coverage": None,
                "query_identity": None,
                "depth": None,
            }
        allele_calls.append(best_allele)

    return allele_calls


MULTICOPY_MIN_DEPTH_RATIO = 0.15


def _substantial_multicopy_hits(hits, min_depth_ratio):
    """
    Given a locus's hits (already the full candidate list), return those that
    are substantial enough to count as multi-copy evidence, best-scoring first.

    For read data every hit carries a depth: at high coverage a handful of
    stray reads map to other, near-identical alleles of the same single-copy
    locus, and kma reports each as a separate low-depth hit. These are not a
    second copy. A secondary hit is only kept when its depth is at least
    min_depth_ratio of the locus's best (deepest) hit, so shallow noise hits
    are dropped while a genuine second copy - which draws comparable coverage -
    is retained.

    When depth is unavailable (assembly/blast hits, where depth is None), no
    ratio test is possible; blast hits have already been deduplicated to
    distinct genomic regions upstream, so every remaining hit is treated as a
    genuine separate copy.
    """
    hits_sorted = sorted(hits, key=lambda h: h["score"], reverse=True)
    depths = [hit.get("depth") for hit in hits_sorted]
    if any(depth is None for depth in depths):
        return hits_sorted
    max_depth = max(depths)
    if max_depth <= 0:
        return hits_sorted
    return [hit for hit in hits_sorted if hit["depth"] >= min_depth_ratio * max_depth]


def find_possible_multicopy_loci(parsed_kma_result, min_depth_ratio=MULTICOPY_MIN_DEPTH_RATIO):
    """
    For each locus with more than one substantial candidate hit, return those
    hits as possible multi-copy evidence - independent of whether any of them
    individually meet the calling thresholds. A genuine second (or third...)
    copy of a locus, if divergent enough from the first, can make kma report it
    as a separate hit rather than merging it into the first;
    build_complete_allele_calls/choose_best_allele only ever keep the single
    best-scoring hit per locus, so this is currently the only place that
    evidence survives.

    "Substantial" is decided by _substantial_multicopy_hits: for read data, a
    secondary hit must reach min_depth_ratio of the locus's best-hit depth,
    which suppresses the many shallow, spurious secondary hits produced at high
    coverage. A locus is only reported when at least two hits survive this test.

    :param parsed_kma_result: The kma results, indexed by locus_id
    :type parsed_kma_result: dict[str, list[dict]]
    :param min_depth_ratio: Minimum depth of a secondary hit relative to the
        locus's best hit for it to count as multi-copy evidence (read data only)
    :type min_depth_ratio: float
    :return: One record per substantial hit, for loci with more than one such hit, sorted by locus_id then score descending
    :rtype: list[dict]
    """
    multicopy_records = []
    for locus_id in sorted(parsed_kma_result):
        kma_results = parsed_kma_result[locus_id]
        if len(kma_results) <= 1:
            continue
        substantial_hits = _substantial_multicopy_hits(kma_results, min_depth_ratio)
        if len(substantial_hits) <= 1:
            continue
        for kma_result in substantial_hits:
            multicopy_records.append({
                "locus_id": locus_id,
                "allele_id": kma_result["allele_id"],
                "query_identity": kma_result["query_identity"],
                "template_coverage": kma_result["template_coverage"],
                "depth": kma_result["depth"],
                "score": kma_result["score"],
            })

    return multicopy_records


def write_possible_multicopy_loci(multicopy_records, multicopy_loci_path):
    """
    Write possible multi-copy locus evidence to a CSV file, one row per hit.

    :param multicopy_records: Records from find_possible_multicopy_loci
    :type multicopy_records: list[dict]
    :param multicopy_loci_path: The path to write the report to
    :type multicopy_loci_path: str
    :return: None
    """
    fieldnames = ["locus_id", "allele_id", "query_identity", "template_coverage", "depth", "score"]
    with open(multicopy_loci_path, 'w') as f:
        writer = csv.DictWriter(f, delimiter=',', fieldnames=fieldnames)
        writer.writeheader()
        for record in multicopy_records:
            writer.writerow(record)


def is_clean_sequence(sequence):
    """
    True if sequence contains only unambiguous bases (A/C/G/T). Used to
    decide whether an observed consensus sequence is trustworthy enough to
    treat as a candidate novel allele.
    """
    return set(sequence) <= CLEAN_BASES


def normalize_sequence_for_hash(sequence):
    """
    Canonical form of a DNA sequence for hashing: lowercase, with alignment
    gaps ("-") and surrounding whitespace removed. This is exactly what
    locidex does before hashing (locidex/format.py), so the same allele
    sequence gets the same md5 in core-typer and locidex profiles.
    """
    return sequence.strip().lower().replace("-", "")


def hash_sequence(sequence):
    """
    Content hash for an allele sequence, used both to embed a stable
    identifier in a prepared scheme (see scripts/prepare_cgmlst_scheme.py)
    and to fingerprint an observed novel-allele candidate for the same
    comparison. The sequence is normalized first (normalize_sequence_for_hash)
    so hashes match locidex's for the same sequence regardless of case.
    MD5 is used only as a content identifier here (not for any security
    purpose).
    """
    return hashlib.md5(normalize_sequence_for_hash(sequence).encode("utf-8")).hexdigest()


def extract_novel_alleles(allele_calls, consensus_by_template, min_coverage=100.0):
    """
    For each "divergent" locus (best hit found, but below the identity/
    coverage thresholds) that nonetheless has full template coverage, pull
    its observed consensus sequence out of kma's "-ef" fsa output and hash
    it - a candidate for submission as a genuinely new allele. Requires full
    coverage (not just whatever --min-coverage the user configured for
    general calling) since a novel allele candidate needs to be complete to
    be submittable, and requires a clean (unambiguous) consensus, matching
    what CGE cgMLSTFinder does for its "hypothetical new allele" output.

    Mutates each qualifying allele_call in place, setting novel_allele_hash.

    :param allele_calls: One allele call record per locus, in scheme order
    :type allele_calls: list[dict]
    :param consensus_by_template: Consensus sequence, indexed by template name (from parsers.parse_kma_consensus_fasta)
    :type consensus_by_template: dict[str, str]
    :param min_coverage: Minimum template_coverage required to treat a divergent locus as a novel-allele candidate
    :type min_coverage: float
    :return: One record per novel-allele candidate found
    :rtype: list[dict]
    """
    novel_alleles = []
    for allele_call in allele_calls:
        if allele_call["call_status"] != "divergent":
            continue
        if allele_call["template_coverage"] is None or allele_call["template_coverage"] < min_coverage:
            continue

        consensus = consensus_by_template.get(allele_call["closest_allele_template"])
        if consensus is None or not is_clean_sequence(consensus):
            continue

        novel_allele_hash = hash_sequence(consensus)
        allele_call["novel_allele_hash"] = novel_allele_hash
        novel_alleles.append({
            "locus_id": allele_call["locus_id"],
            "hash": novel_allele_hash,
            "sequence": consensus,
        })

    return novel_alleles


ASSEMBLY_NOVEL_MIN_IDENTITY = 80.0
ASSEMBLY_NOVEL_MIN_COVERAGE = 80.0

_DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_STOP_CODONS = {"TAA", "TAG", "TGA"}


def reverse_complement(sequence):
    return sequence.translate(_DNA_COMPLEMENT)[::-1]


def count_internal_stops(sequence):
    """Stop codons (bacterial table 11: TAA/TAG/TGA) in frame 1, excluding the final codon."""
    sequence = sequence.upper()
    codons = [sequence[i:i + 3] for i in range(0, len(sequence) - 2, 3)]
    return sum(codon in _STOP_CODONS for codon in codons[:-1])


def template_extent_on_query(hit):
    """
    The query coordinates the matched template would span if the alignment
    were extended to cover the whole template: the hit's query range pushed
    out by the template's unaligned overhangs at each end. This is how
    locidex's "raw" extraction delimits a locus on the assembly.

    :param hit: A blast record (from parsers.parse_blast_result)
    :type hit: dict
    :return: (start, end, template_reversed) - 1-based inclusive query
        coordinates (may fall outside the query), and whether the template
        aligns to the query's reverse strand
    :rtype: tuple[int, int, bool]
    """
    qstart, qend = hit["query_start"], hit["query_end"]
    sstart, send, slen = hit["subject_start"], hit["subject_end"], hit["template_length"]
    if sstart <= send:
        return qstart - (sstart - 1), qend + (slen - send), False
    return qstart - (slen - sstart), qend + (send - 1), True


def observed_assembly_allele(hit, query_sequence, location=None, contig_sequence=None):
    """
    The sample's own sequence for a blast hit's locus, in the template's
    orientation: the region the full template spans (template_extent_on_query).

    When the query CDS's location on its contig is known (assembly input,
    via pyrodigal), the region is cut from the contig - so an allele whose
    ends run past the predicted CDS (e.g. a different start codon call) is
    still recovered whole, matching locidex. Otherwise (user-supplied CDS)
    it's cut from the query CDS itself.

    :return: The observed sequence, or None if the region runs off the end of the contig/CDS
    :rtype: str | None
    """
    start, end, template_reversed = template_extent_on_query(hit)
    if location is not None and contig_sequence is not None:
        _contig_id, cds_start, cds_end, strand = location
        if strand == 1:
            lo, hi, region_reversed = cds_start + start - 1, cds_start + end - 1, False
        else:
            lo, hi, region_reversed = cds_end - end + 1, cds_end - start + 1, True
        source = contig_sequence
    else:
        lo, hi, region_reversed = start, end, False
        source = query_sequence
    if lo < 1 or hi > len(source):
        return None
    sequence = source[lo - 1:hi]
    if region_reversed != template_reversed:
        sequence = reverse_complement(sequence)
    return sequence


def extract_assembly_novel_alleles(allele_calls, query_sequences, cds_locations=None, contig_sequences=None,
                                   min_identity=ASSEMBLY_NOVEL_MIN_IDENTITY, min_coverage=ASSEMBLY_NOVEL_MIN_COVERAGE):
    """
    The assembly/CDS-input counterpart of extract_novel_alleles: for each
    "divergent" locus, take the sample's own sequence at that locus
    (observed_assembly_allele) and hash it, as locidex does.

    A hash is only produced when the best hit is a credible match to the
    locus and the observed sequence is a plausible allele - the same filters
    locidex applies by default (its per-locus db thresholds are 80/80, and
    locidex-nf reports with max_stop 0 / max_ambig 0):
      - query_identity >= min_identity and template_coverage >= min_coverage
      - the region lies within the contig/CDS
      - no ambiguous bases, and no internal stop codons

    Mutates each qualifying allele_call in place, setting novel_allele_hash.

    :param allele_calls: One allele call record per locus (from build_complete_allele_calls over blast hits)
    :type allele_calls: list[dict]
    :param query_sequences: Query CDS sequences, by record id
    :type query_sequences: dict[str, str]
    :param cds_locations: CDS record id -> (contig_id, start, end, strand) (annotation.parse_cds_locations); optional
    :type cds_locations: dict | None
    :param contig_sequences: Assembly contig sequences, by contig id; optional
    :type contig_sequences: dict[str, str] | None
    :return: One record per novel-allele candidate found (same shape as extract_novel_alleles)
    :rtype: list[dict]
    """
    cds_locations = cds_locations or {}
    contig_sequences = contig_sequences or {}
    novel_alleles = []
    for allele_call in allele_calls:
        if allele_call["call_status"] != "divergent":
            continue
        if allele_call.get("query_identity") is None or allele_call["query_identity"] < min_identity:
            continue
        if allele_call.get("template_coverage") is None or allele_call["template_coverage"] < min_coverage:
            continue
        query_sequence = query_sequences.get(allele_call.get("query_seqid"))
        if query_sequence is None:
            continue
        location = cds_locations.get(allele_call["query_seqid"])
        contig_sequence = contig_sequences.get(location[0]) if location else None
        sequence = observed_assembly_allele(allele_call, query_sequence, location, contig_sequence)
        if sequence is None:
            continue
        sequence = sequence.upper()
        if not is_clean_sequence(sequence) or count_internal_stops(sequence) > 0:
            continue

        novel_allele_hash = hash_sequence(sequence)
        allele_call["novel_allele_hash"] = novel_allele_hash
        novel_alleles.append({
            "locus_id": allele_call["locus_id"],
            "hash": novel_allele_hash,
            "sequence": sequence,
        })

    return novel_alleles


def write_novel_alleles(novel_alleles, novel_alleles_path):
    """
    Write candidate novel allele sequences to a FASTA file, one entry per
    locus, headers carrying the locus id and its content hash.

    :param novel_alleles: Novel allele records from extract_novel_alleles
    :type novel_alleles: list[dict]
    :param novel_alleles_path: The path to write the novel alleles fasta to
    :type novel_alleles_path: str
    :return: None
    """
    with open(novel_alleles_path, 'w') as f:
        for novel_allele in novel_alleles:
            f.write(f">{novel_allele['locus_id']} novel_allele_hash={novel_allele['hash']}\n")
            f.write(novel_allele['sequence'] + "\n")


def write_allele_calls(allele_calls_file, allele_calls):
    """
    Write allele calls to a CSV file.

    :param allele_calls_file: The path to the allele calls file
    :type allele_calls_file: str
    :param allele_calls: The allele calls
    :type allele_calls: list[dict]
    :return: None
    """
    output_fieldnames = [
        "locus_id",
        "call_status",
        "allele_id",
        "closest_allele_id",
        "closest_allele_hash",
        "novel_allele_hash",
        "query_identity",
        "template_identity",
        "template_coverage",
        "depth",
        "score",
        "template_length",
        "num_hits",
    ]
    with open(allele_calls_file, 'w') as f:
        writer = csv.DictWriter(f, delimiter=',', fieldnames=output_fieldnames)
        writer.writeheader()
        for allele_call in allele_calls:
            output_record = {fieldname: allele_call.get(fieldname) for fieldname in output_fieldnames}
            writer.writerow(output_record)


ALLELE_FORMATS = ("hash", "id")
DEFAULT_ALLELE_FORMAT = "hash"
MISSING_ALLELE = "-"


def profile_allele(allele_call, allele_format=DEFAULT_ALLELE_FORMAT):
    """
    The value to report for one locus in the allele profile.

    allele_format "hash" (the default) reports md5 content hashes, the
    allele identifiers locidex / profile_dists / GAS work with:
      - called: the catalogued allele's hash (closest_allele_hash). Note that
        when --min-identity/--min-coverage are below 100, this is the hash of
        the catalogued allele the sample was called as, not of the sample's
        own observed sequence.
      - divergent with a novel_allele_hash: that hash, so a new allele still
        contributes to profile distances instead of becoming missing data.
      - anything else: "-".

    allele_format "id" reports the scheme's own allele ids: allele_id when
    called, "-" otherwise (novel alleles have no id, so they are "-").

    :param allele_call: One allele call record (from build_complete_allele_calls)
    :type allele_call: dict
    :param allele_format: "hash" or "id"
    :type allele_format: str
    :return: The profile value for this locus
    :rtype: str
    """
    if allele_format not in ALLELE_FORMATS:
        raise ValueError(f"Unknown allele_format: {allele_format} (expected one of {ALLELE_FORMATS})")

    call_status = allele_call["call_status"]
    if allele_format == "id":
        return allele_call["allele_id"] if call_status == "called" else MISSING_ALLELE

    if call_status == "called":
        return allele_call.get("closest_allele_hash") or MISSING_ALLELE
    if call_status == "divergent" and allele_call.get("novel_allele_hash"):
        return allele_call["novel_allele_hash"]
    return MISSING_ALLELE


def write_allele_profile(allele_calls, allele_profile_path, sample_id, allele_format=DEFAULT_ALLELE_FORMAT):
    """
    Write a "tall" allele profile: one row per locus in the scheme (scheme
    order), with columns sample_id, locus_id, allele. Every locus gets a row
    ("-" when nothing is reported), so each file carries the full locus set
    and profiles from many samples can be combined by concatenation.

    :param allele_calls: One allele call record per locus, in scheme order
    :type allele_calls: list[dict]
    :param allele_profile_path: The path to write the allele profile to
    :type allele_profile_path: str
    :param sample_id: Sample identifier written on every row
    :type sample_id: str
    :param allele_format: "hash" or "id" - see profile_allele()
    :type allele_format: str
    :return: None
    """
    num_called_without_hash = 0
    with open(allele_profile_path, 'w') as f:
        writer = csv.writer(f, delimiter=',')
        writer.writerow(["sample_id", "locus_id", "allele"])
        for allele_call in allele_calls:
            if allele_format == "hash" and allele_call["call_status"] == "called" and not allele_call.get("closest_allele_hash"):
                num_called_without_hash += 1
            writer.writerow([sample_id, allele_call["locus_id"], profile_allele(allele_call, allele_format)])

    if num_called_without_hash:
        logger.warning(
            f"{num_called_without_hash} called locus/loci have no allele hash in the scheme and were "
            f"reported as '{MISSING_ALLELE}' in the hash-based profile. Prepare the scheme with "
            f"scripts/prepare_cgmlst_scheme.py, or use --allele-format id."
        )
