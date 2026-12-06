"""
Per-locus read evidence from the second kma pass.

Why a second pass: the first pass aligns reads against every allele in the
scheme, and kma's ConClave scheme assigns each read to exactly one template.
That's ideal for picking the closest catalogued allele, but when the sample
carries a new allele, reads covering its variants are often assigned to
*other* alleles of the same locus that happen to share those variants. The
best template is left with holes (low depth, kma lowercase bases), so its
consensus is unreliable.

The second pass aligns the reads again against only the best allele of each
locus, so all of a locus's reads pile onto one template. Its consensus is
used for novel alleles, and its per-position base counts (kma -matrix) give
the evidence computed here:

  - depth along the locus, relative to the genome-wide baseline: an
    estimate of copy number (identical or near-identical extra copies draw
    proportionally more reads)
  - "conflict" positions where a second base (or gap) is common: reads from a
    diverged second copy (or a mixed sample) collapsed onto one template

A locus is flagged as possibly multi-copy when its depth is at least
DUPLICATE_MIN_DEPTH_RATIO times the baseline, or when conflicts are dense,
balanced (minor base near 0.5, as two copies would give), spread across the
locus, and at normal depth. These thresholds were chosen on simulated
insertions and checked against five closed Salmonella genomes; see the
README for what they do and don't catch.
"""
import gzip
import logging
import os
import statistics
import subprocess

from . import utils

logger = logging.getLogger(__name__)

# Positions with fewer reads than this count as low-depth.
MIN_POSITION_DEPTH = 5
# A position is a conflict when, at depth >= CONFLICT_MIN_DEPTH, its second most
# common symbol (base or gap) makes up >= CONFLICT_MIN_MINOR_FRACTION of reads.
CONFLICT_MIN_DEPTH = 10
CONFLICT_MIN_MINOR_FRACTION = 0.2
# Read-end effects pile up at locus ends; conflicts there are ignored, and the
# depth summaries use the interior only.
END_TRIM = 20

DUPLICATE_MIN_DEPTH_RATIO = 1.7
DUPLICATE_MIN_CONFLICT_DENSITY = 0.005   # conflicts per bp
DUPLICATE_MIN_CONFLICT_MINOR = 0.3       # median minor fraction at conflicts
DUPLICATE_MIN_CONFLICT_SPAN = 0.5        # fraction of the locus between the first and last conflict
DUPLICATE_CONFLICT_MIN_DEPTH_RATIO = 0.7  # below this, conflicts are more likely stray homologous reads

EVIDENCE_FIELDS = [
    "read_depth",
    "min_read_depth",
    "low_depth_positions",
    "conflict_positions",
    "median_conflict_minor_fraction",
    "conflict_span",
    "copy_number",
]


def build_kma_pass2_command(params):
    """
    kma command for the second pass: like the first pass, but against the
    one-allele-per-locus index, with -matrix (per-position base counts) and
    without -and. With -and, a template must also pass kma's significance
    test against its expected random score, which is derived from the
    template's share of the whole database - meaningless here, where every
    template was already chosen, and in a db this small it drops genuinely
    covered loci.
    """
    return [
        "kma",
        "-t", str(params['threads']),
        "-ef",
        "-cge",
        "-1t1",
        "-mem_mode",
        "-boot",
        "-matrix",
        "-t_db", params['index'],
        "-ipe", params['R1'], params['R2'],
        "-tmp", os.path.join(params['tmpdir'], "kma-pass2-tmp") + os.sep,
        "-o", os.path.join(params['tmpdir'], "kma-pass2"),
    ]


def write_best_templates_fasta(allele_calls, scheme_fasta, kma_index, output_path):
    """
    Write the best template of every locus with a first-pass hit to FASTA:
    from the scheme's combined FASTA if there is one, otherwise exported from
    the first-pass kma index (kma seq2fasta), since a prefix-style scheme may
    only ship the index.

    :return: Number of templates written
    :rtype: int
    """
    wanted = {call["closest_allele_template"] for call in allele_calls if call.get("closest_allele_template")}
    if scheme_fasta and os.path.isfile(scheme_fasta):
        num_written = 0
        with open(scheme_fasta) as f, open(output_path, "w") as out:
            keep = False
            for line in f:
                if line.startswith(">"):
                    keep = line[1:].split()[0] in wanted
                    num_written += keep
                if keep:
                    out.write(line if line.endswith("\n") else line + "\n")
        return num_written

    # seq2fasta's -seqs takes 1-based template numbers, in .name file order
    numbers = []
    with open(f"{kma_index}.name") as f:
        for number, line in enumerate(f, start=1):
            if line.strip() in wanted:
                numbers.append(str(number))
    if not numbers:
        open(output_path, "w").close()
        return 0
    with open(output_path, "w") as out:
        subprocess.run(["kma", "seq2fasta", "-t_db", kma_index, "-seqs", ",".join(numbers)],
                       stdout=out, check=True)
    return len(numbers)


def run_second_pass(allele_calls, scheme_fasta, kma_index, R1, R2, tmpdir, threads=1):
    """
    Build the one-allele-per-locus index and run the second kma pass.

    :param kma_index: The first pass's kma index prefix (templates are exported from it if scheme_fasta is missing)
    :return: Prefix of the second-pass outputs (<tmpdir>/kma-pass2: .res, .fsa, .mat.gz),
        or None if the first pass found no loci (nothing to realign to)
    :rtype: str | None
    """
    best_fasta = os.path.join(tmpdir, "pass2-templates.fasta")
    index = os.path.join(tmpdir, "pass2-templates")
    num_templates = write_best_templates_fasta(allele_calls, scheme_fasta, kma_index, best_fasta)
    if num_templates == 0:
        logger.warning("No loci found in the first pass; skipping the second pass")
        return None
    logger.info(f"Second pass: aligning reads to the best allele of each of {num_templates} loci")
    utils.run_command(["kma_index", "-i", best_fasta, "-o", index])
    os.makedirs(os.path.join(tmpdir, "kma-pass2-tmp"), exist_ok=True)
    utils.run_command(build_kma_pass2_command({
        "threads": threads, "index": index, "R1": R1, "R2": R2, "tmpdir": tmpdir,
    }))
    prefix = os.path.join(tmpdir, "kma-pass2")
    for suffix in (".res", ".fsa", ".mat.gz"):
        if not os.path.exists(prefix + suffix):
            logger.error(f"Second kma pass failed. Missing output file: {prefix + suffix}")
            raise SystemExit(1)
    return prefix


def parse_kma_matrix(matrix_path):
    """
    Parse kma's -matrix output: per template, one row per alignment column
    with the template base and counts of A, C, G, T, N and gap. Rows whose
    template base is '-' are insertions relative to the template.

    :return: template name -> list of (template_base, [A, C, G, T, N, gap])
    :rtype: dict[str, list[tuple[str, list[int]]]]
    """
    matrices, name = {}, None
    opener = gzip.open if matrix_path.endswith(".gz") else open
    with opener(matrix_path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                name = line[1:]
                matrices[name] = []
            elif line and name is not None:
                fields = line.split("\t")
                matrices[name].append((fields[0], [int(x) for x in fields[1:7]]))
    return matrices


def locus_evidence(rows):
    """
    Summarize one template's matrix rows (see module docstring).

    :return: dict with read_depth (median interior depth), min_read_depth,
        low_depth_positions, conflict_positions, median_conflict_minor_fraction,
        conflict_span and conflict_density; None if there are no rows
    :rtype: dict | None
    """
    depths = []
    conflicts = []  # (position, minor fraction)
    position = -1
    length = sum(1 for base, _ in rows if base != "-")
    for base, counts in rows:
        if base == "-":
            continue
        position += 1
        depth = sum(counts)
        depths.append(depth)
        if depth >= CONFLICT_MIN_DEPTH and END_TRIM <= position < length - END_TRIM:
            minor = sorted(counts, reverse=True)[1] / depth
            if minor >= CONFLICT_MIN_MINOR_FRACTION:
                conflicts.append((position, minor))
    if not depths:
        return None
    interior = depths[END_TRIM:length - END_TRIM] or depths
    span = (conflicts[-1][0] - conflicts[0][0] + 1) / length if len(conflicts) >= 2 else 0.0
    return {
        "read_depth": statistics.median(interior),
        "min_read_depth": min(interior),
        "low_depth_positions": sum(depth < MIN_POSITION_DEPTH for depth in interior),
        "conflict_positions": len(conflicts),
        "conflict_density": len(conflicts) / length,
        "median_conflict_minor_fraction": round(statistics.median(m for _, m in conflicts), 3) if conflicts else 0.0,
        "conflict_span": round(span, 3),
    }


def baseline_depth(evidence_by_locus, allele_calls):
    """
    The genome-wide reference depth for copy-number estimates: the median
    read_depth over loci that look single-copy and fully covered (no
    conflicts, no low-depth positions, one first-pass hit).

    :rtype: float | None
    """
    num_hits = {call["locus_id"]: call.get("num_hits", 0) for call in allele_calls}
    depths = [
        ev["read_depth"] for locus, ev in evidence_by_locus.items()
        if ev["conflict_positions"] == 0 and ev["low_depth_positions"] == 0 and num_hits.get(locus) == 1
    ]
    if not depths:
        depths = [ev["read_depth"] for ev in evidence_by_locus.values()]
    baseline = statistics.median(depths) if depths else 0
    return baseline or None


def duplicate_evidence(ev, min_depth_ratio=DUPLICATE_MIN_DEPTH_RATIO):
    """
    Which duplicate signal (if any) a locus shows: "depth" (copy_number >=
    min_depth_ratio), "mixed_bases" (dense, balanced, locus-wide conflicts at
    normal depth), both joined with "+", or None.
    """
    reasons = []
    copy_number = ev.get("copy_number")
    if copy_number is not None and copy_number >= min_depth_ratio:
        reasons.append("depth")
    if (
        (copy_number is None or copy_number >= DUPLICATE_CONFLICT_MIN_DEPTH_RATIO)
        and ev["conflict_density"] >= DUPLICATE_MIN_CONFLICT_DENSITY
        and ev["median_conflict_minor_fraction"] >= DUPLICATE_MIN_CONFLICT_MINOR
        and ev["conflict_span"] >= DUPLICATE_MIN_CONFLICT_SPAN
    ):
        reasons.append("mixed_bases")
    return "+".join(reasons) or None


MINOR_FRACTION_BIN_WIDTH = 0.01


def minor_fraction_histogram(matrices, templates=None):
    """
    Genome-wide distribution of the minor-base fraction: for every interior
    position (END_TRIM from each end) with >= CONFLICT_MIN_DEPTH reads, the
    share of reads carrying the second most common symbol (base or gap),
    binned from 0 to 0.5 in MINOR_FRACTION_BIN_WIDTH steps.

    A pure isolate puts nearly everything in the lowest bins (sequencing
    error); reads from a second strain mixed in at fraction f add a second
    mode near f across many loci; duplicated or paralogous loci add a few
    positions near 0.5.

    :param matrices: Parsed kma matrix (parse_kma_matrix)
    :param templates: Only count these templates (default: all)
    :return: list of (bin_start, bin_end, positions), bins in order
    :rtype: list[tuple[float, float, int]]
    """
    num_bins = round(0.5 / MINOR_FRACTION_BIN_WIDTH)
    counts = [0] * num_bins
    for template, rows in matrices.items():
        if templates is not None and template not in templates:
            continue
        length = sum(1 for base, _ in rows if base != "-")
        position = -1
        for base, row_counts in rows:
            if base == "-":
                continue
            position += 1
            if not (END_TRIM <= position < length - END_TRIM):
                continue
            depth = sum(row_counts)
            if depth < CONFLICT_MIN_DEPTH:
                continue
            minor = sorted(row_counts, reverse=True)[1] / depth
            counts[min(int(minor / MINOR_FRACTION_BIN_WIDTH), num_bins - 1)] += 1
    return [(round(i * MINOR_FRACTION_BIN_WIDTH, 2), round((i + 1) * MINOR_FRACTION_BIN_WIDTH, 2), n)
            for i, n in enumerate(counts)]


def write_minor_fraction_histogram(histogram, path):
    """Write minor_fraction_histogram() output as CSV: bin_start,bin_end,positions."""
    with open(path, "w") as f:
        f.write("bin_start,bin_end,positions\n")
        for start, end, n in histogram:
            f.write(f"{start:.2f},{end:.2f},{n}\n")


def annotate_read_evidence(allele_calls, pass2_matrix, pass2_results=None,
                           min_depth_ratio=DUPLICATE_MIN_DEPTH_RATIO):
    """
    Annotate allele calls in place with second-pass read evidence
    (EVIDENCE_FIELDS), the second pass's template coverage
    (consensus_coverage, used to decide novel-allele completeness), and the
    duplicate flag (multicopy / multicopy_evidence).

    :param allele_calls: Allele calls from the first pass (build_complete_allele_calls)
    :param pass2_matrix: kma -matrix output of the second pass: a path, or already parsed (parse_kma_matrix)
    :param pass2_results: Second-pass kma results by locus (parsers.parse_kma_result), for template coverage
    :param min_depth_ratio: copy_number at or above which a locus is flagged
    :return: The baseline depth used for copy_number (None if it couldn't be determined)
    :rtype: float | None
    """
    matrices = parse_kma_matrix(pass2_matrix) if isinstance(pass2_matrix, str) else pass2_matrix
    pass2_results = pass2_results or {}
    evidence_by_locus = {}
    for call in allele_calls:
        template = call.get("closest_allele_template")
        if template is None or template not in matrices:
            continue
        ev = locus_evidence(matrices[template])
        if ev is not None:
            evidence_by_locus[call["locus_id"]] = ev

    baseline = baseline_depth(evidence_by_locus, allele_calls)
    for call in allele_calls:
        ev = evidence_by_locus.get(call["locus_id"])
        if ev is None:
            continue
        ev["copy_number"] = round(ev["read_depth"] / baseline, 2) if baseline else None
        call.update({field: ev[field] for field in EVIDENCE_FIELDS})
        hits = pass2_results.get(call["locus_id"])
        if hits:
            call["consensus_coverage"] = hits[0].get("template_coverage")
        reason = duplicate_evidence(ev, min_depth_ratio)
        call["multicopy"] = reason is not None
        call["multicopy_evidence"] = reason
    return baseline
