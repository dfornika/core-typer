#!/usr/bin/env python3

import argparse
import datetime
import logging
import os
import shutil
import sys

from . import __version__
from . import alignment
from . import annotation
from . import allele_calling
from . import qc
from . import config
from . import parsers
from . import utils
from . import merge
from . import report
from . import metadata
from . import scheme as scheme_mod
from . import read_evidence


def main():
    # Subcommand dispatch: "core-typer merge ..." combines allele profiles.
    # Typing itself stays the bare "core-typer --R1 ..." form for compatibility.
    if len(sys.argv) > 1 and sys.argv[1] == 'merge':
        return merge.main(sys.argv[2:])
    if len(sys.argv) > 1 and sys.argv[1] == 'report':
        return report.main(sys.argv[2:])

    parser = argparse.ArgumentParser(description='A cgMLST Typing Tool',
                                     epilog='To combine allele profiles from many samples into one matrix, run: core-typer merge --help. '
                                            'For an HTML QC report over output directories, run: core-typer report --help')
    parser.add_argument('-v', '--version', action='version', version='%(prog)s ' + __version__)
    parser.add_argument('-t', '--threads', type=int, default=1, help='Number of CPU threads to use (default: 1)')
    parser.add_argument('-s', '--sample-id', '-p', '--prefix', dest='sample_id',
                        help='Sample id written to the allele profile (default: derived from the R1, assembly, or CDS file name). -p/--prefix is a deprecated alias.')
    parser.add_argument('--allele-format', choices=allele_calling.ALLELE_FORMATS, default=allele_calling.DEFAULT_ALLELE_FORMAT,
                        help='Allele identifiers in allele_profile.csv: md5 content hashes (locidex/GAS-compatible; requires a hash-prepared scheme) or the scheme\'s allele ids (default: %(default)s)')
    parser.add_argument('--min-identity', type=float, default=100.0, help='Minimum percent identity (default: 100.0)')
    parser.add_argument('--min-coverage', type=float, default=100.0, help='Minimum percent coverage (default: 100.0)')
    parser.add_argument('--duplicate-depth-ratio', type=float, default=read_evidence.DUPLICATE_MIN_DEPTH_RATIO,
                        help='For read input, flag a locus as possibly multi-copy when its read depth is at least this many times the genome-wide baseline (default: %(default)s)')
    parser.add_argument('--R1', help='Read 1')
    parser.add_argument('--R2', help='Read 2')
    parser.add_argument('--assembly', help='Assembly/contigs fasta; CDS are extracted with pyrodigal before typing (alternative to --R1/--R2)')
    parser.add_argument('--cds', help='Pre-extracted CDS fasta, one record per gene, e.g. from prodigal/prokka/bakta (alternative to --assembly)')
    parser.add_argument('--scheme', help='cgMLST scheme: a core-typer scheme file prefix, or a locidex database directory')
    parser.add_argument('--tmpdir', default='./tmp', help='Temporary directory (default: ./tmp)')
    parser.add_argument('--no-cleanup', action='store_true', help='Do not cleanup temporary directory')
    parser.add_argument('--log-level', default='info', help='Log level (default: info)')
    parser.add_argument('--outdir', help='Output directory')
    args = parser.parse_args()

    config.configure_logging({'log_level': args.log_level})
    started_at = metadata.utc_now()

    args = utils.validate_args(args, parser)
    sample_id = utils.derive_sample_id(args)
    logging.info(f"Sample id: {sample_id}")

    now_str = datetime.datetime.now().strftime("%Y%m%d%H%M%S")
    analysis_tmpdir = os.path.join(args.tmpdir, f"{now_str}-core-typer-tmp")
    if not os.path.exists(analysis_tmpdir):
        os.makedirs(analysis_tmpdir)

    if not os.path.exists(args.outdir):
        os.makedirs(args.outdir)

    is_blast = bool(args.assembly or args.cds)

    scheme = scheme_mod.resolve_scheme(args.scheme)
    if scheme.is_locidex:
        logging.info(f"Using locidex db: {args.scheme} ({len(scheme.locus_ids(is_blast))} loci)")

    alignment_params = {
        'threads': args.threads,
        'tmpdir': analysis_tmpdir,
    }
    if is_blast:
        alignment_params['scheme'] = scheme.blast_db
    else:
        alignment_params['scheme'] = scheme_mod.ensure_kma_index(scheme, os.path.join(analysis_tmpdir, "kma-index"))
    if is_blast:
        if args.cds:
            query_cds_file = args.cds
        else:
            query_cds_file = os.path.join(analysis_tmpdir, "cds.fasta")
            logging.info(f"Extracting CDS from assembly with pyrodigal: {args.assembly}")
            num_cds = annotation.extract_cds(args.assembly, query_cds_file)
            logging.info(f"Extracted {num_cds} CDS: {query_cds_file}")
        alignment_params['query'] = query_cds_file
    else:
        alignment_params['R1'] = args.R1
        alignment_params['R2'] = args.R2

    alignment.run_alignment(alignment_params)

    if is_blast:
        blast_result_file = os.path.join(analysis_tmpdir, "blast-out.tsv")
        logging.debug(f"Parsing blast result file: {blast_result_file}")
        parsed_alignment_result = parsers.parse_blast_result(blast_result_file, template_parser=scheme.parse_template)
        logging.debug(f"Parsing blast result file completed: {blast_result_file}")
        # Persist the raw blast hits (header included) to the output dir so they
        # remain reviewable after the tmp directory is cleaned up.
        blast_hits_file = os.path.join(args.outdir, "blast_hits.tsv")
        logging.info(f"Writing blast hits: {blast_hits_file}")
        shutil.copyfile(blast_result_file, blast_hits_file)
        locus_ids = scheme.locus_ids(is_blast=True)
    else:
        kma_result_file = os.path.join(analysis_tmpdir, "kma-out.res")
        logging.debug(f"Parsing kma result file: {kma_result_file}")
        parsed_alignment_result = parsers.parse_kma_result(kma_result_file, template_parser=scheme.parse_template)
        logging.debug(f"Parsing kma result file completed: {kma_result_file}")
        locus_ids = scheme.locus_ids(is_blast=False)

    allele_calls = allele_calling.build_complete_allele_calls(
        locus_ids,
        parsed_alignment_result,
        min_identity=args.min_identity,
        min_coverage=args.min_coverage,
    )

    if is_blast:
        num_multicopy = allele_calling.annotate_multiple_hit_loci(allele_calls, parsed_alignment_result)
    else:
        # Second pass: realign the reads against only the best allele of each
        # locus, so a locus's reads aren't split across its catalogued alleles.
        # Its consensus is used for novel alleles and its per-position counts
        # for the read evidence / duplicate flag (see read_evidence).
        pass2_prefix = read_evidence.run_second_pass(
            allele_calls, scheme.fasta, alignment_params['scheme'], args.R1, args.R2, analysis_tmpdir, threads=args.threads,
        )
        baseline = None
        if pass2_prefix is None:
            consensus_by_template = {}
        else:
            pass2_results = parsers.parse_kma_result(f"{pass2_prefix}.res", template_parser=scheme.parse_template)
            pass2_matrices = read_evidence.parse_kma_matrix(f"{pass2_prefix}.mat.gz")
            baseline = read_evidence.annotate_read_evidence(
                allele_calls, pass2_matrices, pass2_results, min_depth_ratio=args.duplicate_depth_ratio,
            )
            logging.info(f"Second pass baseline read depth: {baseline}")
            minor_fractions_file = os.path.join(args.outdir, "minor_base_fractions.csv")
            read_evidence.write_minor_fraction_histogram(
                read_evidence.minor_fraction_histogram(pass2_matrices), minor_fractions_file,
            )
            logging.info(f"Writing minor-base fraction histogram: {minor_fractions_file}")
            consensus_by_template = parsers.parse_kma_consensus_fasta(f"{pass2_prefix}.fsa")
        num_multicopy = sum(1 for call in allele_calls if call.get("multicopy"))
    logging.info(f"{num_multicopy} locus/loci flagged as possibly multi-copy")

    if is_blast:
        # The sample's own sequence at each divergent locus comes from the
        # assembly (or supplied CDS) itself.
        query_sequences = dict(annotation.read_fasta(query_cds_file))
        if args.assembly:
            cds_locations = annotation.parse_cds_locations(query_cds_file)
            contig_sequences = dict(annotation.read_fasta(args.assembly))
        else:
            cds_locations, contig_sequences = None, None
        novel_alleles = allele_calling.extract_assembly_novel_alleles(
            allele_calls, query_sequences, cds_locations=cds_locations, contig_sequences=contig_sequences,
        )
    else:
        novel_alleles = allele_calling.extract_novel_alleles(allele_calls, consensus_by_template)
    novel_alleles_file = os.path.join(args.outdir, "novel_alleles.fsa")
    logging.info(f"Writing {len(novel_alleles)} candidate novel allele(s): {novel_alleles_file}")
    allele_calling.write_novel_alleles(allele_calls, novel_alleles_file, sample_id=sample_id)
    rejected_novel_alleles_file = os.path.join(args.outdir, "rejected_novel_alleles.fsa")
    num_rejected = allele_calling.write_rejected_novel_alleles(allele_calls, rejected_novel_alleles_file, sample_id=sample_id)
    logging.info(f"Writing {num_rejected} rejected novel allele candidate(s): {rejected_novel_alleles_file}")

    qc_stats = qc.calculate_qc_stats(allele_calls)
    qc_stats['baseline_read_depth'] = baseline if not is_blast else None

    qc_stats_file = os.path.join(args.outdir, 'qc.csv')
    logging.info(f"Writing QC stats: {qc_stats_file}")
    qc.write_qc_stats(qc_stats, qc_stats_file)
    logging.debug(f"Writing QC stats completed: {qc_stats_file}")

    allele_calls_file = os.path.join(args.outdir, "allele_calls.csv")
    logging.info(f"Writing allele calls: {allele_calls_file}")
    allele_calling.write_allele_calls(allele_calls_file, allele_calls, sample_id=sample_id, allele_format=args.allele_format)
    logging.debug(f"Writing allele calls completed: {allele_calls_file}")

    allele_profile_file = os.path.join(args.outdir, "allele_profile.csv")
    logging.info(f"Writing allele profile: {allele_profile_file}")
    allele_calling.write_allele_profile(allele_calls, allele_profile_file, sample_id, allele_format=args.allele_format)
    logging.debug(f"Writing allele profile completed: {allele_profile_file}")

    outputs = {
        "allele_profile": allele_profile_file,
        "allele_calls": allele_calls_file,
        "novel_alleles": novel_alleles_file,
        "rejected_novel_alleles": rejected_novel_alleles_file,
        "qc": qc_stats_file,
    }
    if is_blast:
        outputs["blast_hits"] = blast_hits_file
    elif os.path.exists(os.path.join(args.outdir, "minor_base_fractions.csv")):
        outputs["minor_base_fractions"] = os.path.join(args.outdir, "minor_base_fractions.csv")
    run_metadata_file = os.path.join(args.outdir, "run_metadata.json")
    run_metadata = metadata.build_run_metadata(
        args, sample_id, scheme, len(locus_ids), started_at, metadata.utc_now(), qc_stats, allele_calls, outputs,
    )
    logging.info(f"Writing run metadata: {run_metadata_file}")
    metadata.write_run_metadata(run_metadata, run_metadata_file)

    if not args.no_cleanup:
        shutil.rmtree(analysis_tmpdir)
        logging.info(f"Deleted tmp directory: {analysis_tmpdir}")
    else:
        logging.info(f"Skipped deleting tmp directory: {analysis_tmpdir}")


if __name__ == '__main__':
    main()
