"""
core-typer merge: combine "tall" allele profiles (sample_id,locus_id,allele -
the allele_profile.csv core-typer writes) into one "wide" sample x locus
matrix, the input format profile_dists / GAS expect.

Concatenation alone doesn't produce that: the matrix needs one column per
locus across *all* inputs, and inputs don't necessarily share a locus set
(wgMLST/accessory loci, different scheme versions, tall profiles from other
tools). Loci a sample has no row for are filled with "-", which
profile_dists treats as missing.

Inputs are read in two passes so memory stays bounded by the largest single
input file, not by the whole merged matrix: the first pass collects the
locus set and validates every file, the second writes one matrix row per
sample.
"""
import argparse
import csv
import logging
import sys

from . import config
from .allele_calling import MISSING_ALLELE

logger = logging.getLogger(__name__)

TALL_PROFILE_FIELDS = ["sample_id", "locus_id", "allele"]


class MergeError(Exception):
    pass


def _read_tall_profile(path):
    """
    Yield (sample_id, locus_id, allele) from one tall profile CSV, checking
    its header.
    """
    with open(path, newline='') as f:
        reader = csv.DictReader(f)
        missing = [field for field in TALL_PROFILE_FIELDS if field not in (reader.fieldnames or [])]
        if missing:
            raise MergeError(f"{path}: not a tall allele profile (missing column(s): {', '.join(missing)})")
        for line_num, row in enumerate(reader, start=2):
            sample_id = (row["sample_id"] or "").strip()
            locus_id = (row["locus_id"] or "").strip()
            if not sample_id or not locus_id:
                raise MergeError(f"{path}:{line_num}: empty sample_id or locus_id")
            allele = (row["allele"] or "").strip() or MISSING_ALLELE
            yield sample_id, locus_id, allele


def collect_loci_and_samples(profile_paths):
    """
    First pass: validate every input and collect the merged locus order and
    sample order.

    Loci are ordered by first appearance across the inputs (in input order),
    which for core-typer output against one scheme is scheme order. A sample
    may only appear in one input file, and a (sample, locus) pair only once.

    :param profile_paths: Tall profile CSV paths
    :type profile_paths: list[str]
    :return: (locus_ids, sample_ids), each in first-seen order
    :rtype: tuple[list[str], list[str]]
    :raises MergeError: on a malformed input, a sample split across files, or a duplicate (sample, locus) row
    """
    locus_ids = {}
    sample_file = {}
    for path in profile_paths:
        seen_pairs = set()
        for sample_id, locus_id, _allele in _read_tall_profile(path):
            owner = sample_file.setdefault(sample_id, path)
            if owner != path:
                raise MergeError(f"sample '{sample_id}' appears in more than one input: {owner} and {path}")
            if (sample_id, locus_id) in seen_pairs:
                raise MergeError(f"{path}: duplicate row for sample '{sample_id}', locus '{locus_id}'")
            seen_pairs.add((sample_id, locus_id))
            locus_ids.setdefault(locus_id, None)
    return list(locus_ids), list(sample_file)


def write_wide_profile(profile_paths, locus_ids, output):
    """
    Second pass: write the wide matrix (tab-separated, header "sample_id"
    then one column per locus, one row per sample). Loci a sample has no
    row for are written as "-". Rows for loci not in locus_ids are dropped.

    :param profile_paths: Tall profile CSV paths (already validated by collect_loci_and_samples)
    :type profile_paths: list[str]
    :param locus_ids: Matrix columns, in order
    :type locus_ids: list[str]
    :param output: Writable text stream
    :return: Number of sample rows written
    :rtype: int
    """
    writer = csv.writer(output, delimiter='\t', lineterminator='\n')
    writer.writerow(["sample_id"] + list(locus_ids))
    num_samples = 0
    for path in profile_paths:
        alleles_by_sample = {}
        for sample_id, locus_id, allele in _read_tall_profile(path):
            alleles_by_sample.setdefault(sample_id, {})[locus_id] = allele
        for sample_id, alleles in alleles_by_sample.items():
            writer.writerow([sample_id] + [alleles.get(locus_id, MISSING_ALLELE) for locus_id in locus_ids])
            num_samples += 1
    return num_samples


def read_list_file(path):
    """One entry per line; blank lines and lines starting with '#' are skipped."""
    with open(path) as f:
        return [line.strip() for line in f if line.strip() and not line.lstrip().startswith('#')]


def merge_profiles(profile_paths, output, loci=None):
    """
    Merge tall profiles into a wide matrix written to output.

    :param profile_paths: Tall profile CSV paths
    :type profile_paths: list[str]
    :param output: Writable text stream
    :param loci: Optional fixed column set/order. Loci listed but absent from
        every input are written as all "-"; loci in the inputs but not
        listed are dropped.
    :type loci: list[str] | None
    :return: (num_samples, num_loci)
    :rtype: tuple[int, int]
    """
    found_loci, _sample_ids = collect_loci_and_samples(profile_paths)
    if loci is not None:
        found = set(found_loci)
        not_found = [locus_id for locus_id in loci if locus_id not in found]
        dropped = len(found - set(loci))
        if not_found:
            logger.warning(f"{len(not_found)} locus/loci from --loci were not found in any input; written as '{MISSING_ALLELE}'")
        if dropped:
            logger.info(f"Dropping {dropped} locus/loci not listed in --loci")
        locus_ids = list(dict.fromkeys(loci))
    else:
        locus_ids = found_loci
    num_samples = write_wide_profile(profile_paths, locus_ids, output)
    return num_samples, len(locus_ids)


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog='core-typer merge',
        description='Merge tall allele profiles (sample_id,locus_id,allele) into one wide, tab-separated '
                    'sample x locus matrix for profile_dists / GAS. Loci missing from a sample are written as "-".',
    )
    parser.add_argument('profiles', nargs='*', help='Tall allele profile CSV(s), e.g. core-typer allele_profile.csv files')
    parser.add_argument('-i', '--input-list', help='File listing tall profile paths, one per line (in addition to any given as arguments)')
    parser.add_argument('-o', '--output', default='-', help='Output TSV path (default: stdout)')
    parser.add_argument('--loci', help='File listing loci to use as matrix columns, one per line, in order (default: all loci found, in first-seen order)')
    parser.add_argument('--log-level', default='info', help='Log level (default: info)')
    args = parser.parse_args(argv)

    config.configure_logging({'log_level': args.log_level})

    profile_paths = list(args.profiles)
    if args.input_list:
        profile_paths += read_list_file(args.input_list)
    if not profile_paths:
        parser.error("no input profiles given (pass them as arguments and/or with --input-list)")
    loci = read_list_file(args.loci) if args.loci else None
    # Accept a locidex db's cgmlst.loci.txt as-is: it has a "locus_name" header line.
    if loci and loci[0] in ('locus_name', 'locus_id'):
        loci = loci[1:]

    try:
        if args.output == '-':
            num_samples, num_loci = merge_profiles(profile_paths, sys.stdout, loci=loci)
        else:
            with open(args.output, 'w', newline='') as out:
                num_samples, num_loci = merge_profiles(profile_paths, out, loci=loci)
    except (MergeError, OSError) as e:
        logging.error(str(e))
        sys.exit(1)

    logging.info(f"Merged {num_samples} sample(s) x {num_loci} locus/loci from {len(profile_paths)} file(s)")


if __name__ == '__main__':
    main()
