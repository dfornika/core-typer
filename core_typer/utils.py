import glob
import importlib.util
import json
import logging
import os
import re
import shutil
import subprocess
import sys

from . import parsers

def validate_args(args, parser):
    """
    Validate the arguments, including pre-flight checks that the kma
    executable is available and that input files exist, so failures are
    reported clearly instead of surfacing as a cryptic downstream error.
    """
    has_reads = args.R1 is not None or args.R2 is not None
    has_assembly = args.assembly is not None
    has_cds = args.cds is not None
    # Assembly and CDS input both take the blast path; assembly just has CDS
    # extracted first.
    has_blast_input = has_assembly or has_cds

    if args.scheme is None or args.outdir is None or (not has_reads and not has_blast_input):
        parser.print_help()
        sys.exit(1)

    errors = []

    if sum([has_reads, has_assembly, has_cds]) > 1:
        errors.append("Provide exactly one input type: --R1/--R2 (reads), --assembly, or --cds.")
    elif has_reads and (args.R1 is None or args.R2 is None):
        errors.append("Both --R1 and --R2 are required when typing from reads.")
    elif has_reads:
        for label, path in [('R1', args.R1), ('R2', args.R2)]:
            if not os.path.isfile(path):
                errors.append(f"{label} file not found: {path}")
    elif has_assembly:
        if not os.path.isfile(args.assembly):
            errors.append(f"assembly file not found: {args.assembly}")
    elif has_cds:
        if not os.path.isfile(args.cds):
            errors.append(f"cds file not found: {args.cds}")

    if has_assembly and importlib.util.find_spec('pyrodigal') is None:
        errors.append("pyrodigal is required for --assembly (CDS extraction). Install it (pip install pyrodigal) or supply pre-extracted CDS with --cds.")

    # Imported here, not at module level: scheme imports utils (run_command).
    from . import scheme as scheme_mod
    is_locidex = scheme_mod.is_locidex_db(args.scheme)

    if has_blast_input:
        if shutil.which('blastn') is None:
            errors.append("blastn executable not found on PATH. Install blast (e.g. conda install -c bioconda blast) and ensure it is on PATH.")
        blast_prefix = scheme_mod.locidex_nucleotide_prefix(args.scheme) if is_locidex else args.scheme
        # A blast nucleotide db can be single-volume (<prefix>.nin/.nsq),
        # or - for any db over ~1GB, which includes essentially every real
        # cgMLST scheme - multi-volume: individual volumes (<prefix>.00.nin,
        # <prefix>.01.nin, ...) plus a <prefix>.nal alias file that blastn
        # resolves from the same -db <prefix> argument. Accept any of these.
        single_volume = os.path.isfile(f"{blast_prefix}.nin") and os.path.isfile(f"{blast_prefix}.nsq")
        multi_volume = os.path.isfile(f"{blast_prefix}.nal") or bool(glob.glob(f"{blast_prefix}.[0-9][0-9].nin"))
        if not (single_volume or multi_volume):
            if is_locidex:
                errors.append(f"locidex db {args.scheme} has no nucleotide blast db (expected {blast_prefix}.nin/.nsq).")
            else:
                errors.append(
                    f"Missing blast-indexed scheme files for {args.scheme} (expected "
                    f"{args.scheme}.nin/.nsq, a {args.scheme}.nal alias, or {args.scheme}.NN.nin "
                    f"volumes). Run makeblastdb -in <scheme.fasta> -dbtype nucl -out {args.scheme}"
                )
        blast_version_error = check_blast_db_version_support(blast_prefix)
        if blast_version_error:
            errors.append(blast_version_error)
        if not os.path.isfile(f"{blast_prefix}.fasta"):
            if is_locidex:
                errors.append(f"locidex db {args.scheme} is missing its nucleotide FASTA: {blast_prefix}.fasta")
            else:
                errors.append(
                    f"Missing {args.scheme}.fasta - for --assembly runs, the combined scheme FASTA passed to "
                    f"makeblastdb must also be kept alongside the blast db, named <scheme>.fasta, so the full "
                    f"locus list can be read directly from it."
                )
    else:
        if shutil.which('kma') is None:
            errors.append("kma executable not found on PATH. Install kma (https://bitbucket.org/genomicepidemiology/kma) and ensure it is on PATH.")
        if is_locidex:
            resolved = scheme_mod.resolve_scheme(args.scheme, load_meta=False)
            if not scheme_mod.kma_index_is_complete(resolved.kma_db):
                # Built automatically on first use (scheme.ensure_kma_index).
                if shutil.which('kma_index') is None:
                    errors.append("kma_index executable not found on PATH; it is needed to index the locidex db for read input.")
                if not os.path.isfile(resolved.fasta):
                    errors.append(f"locidex db {args.scheme} is missing its nucleotide FASTA: {resolved.fasta}")
        else:
            for scheme_ext in ['.name', '.comp.b']:
                scheme_file = f"{args.scheme}{scheme_ext}"
                if not os.path.isfile(scheme_file):
                    errors.append(f"Missing expected kma-indexed scheme file: {scheme_file}")
            comp_b = f"{args.scheme}.comp.b"
            if os.path.isfile(comp_b) and os.path.getsize(comp_b) == 0 and os.path.isfile(f"{args.scheme}.name") and os.path.getsize(f"{args.scheme}.name") > 0:
                errors.append(f"{comp_b} is empty - the kma index build was probably killed (out of memory) before finishing. Re-run kma_index.")

    # A hash-based profile needs allele hashes in the scheme's template names.
    # Check up front (only once the scheme files are known to exist) rather
    # than discovering it after a long alignment. locidex dbs always carry
    # hashes (meta.json dna_seq_hash).
    if not errors and not is_locidex and getattr(args, 'allele_format', 'hash') == 'hash':
        if has_blast_input:
            names_path, is_fasta = f"{args.scheme}.fasta", True
        else:
            names_path, is_fasta = f"{args.scheme}.name", False
        if not parsers.scheme_has_allele_hashes(names_path, is_fasta=is_fasta):
            errors.append(
                f"Scheme {args.scheme} has no allele hashes in its template names, which the default "
                f"hash-based profile (--allele-format hash) requires. Re-prepare the scheme with "
                f"scripts/prepare_cgmlst_scheme.py, or run with --allele-format id."
            )

    if errors:
        for error in errors:
            logging.error(error)
        sys.exit(1)

    return args


BLAST_DB_V5_MIN_VERSION = (2, 10)


def get_blastn_version():
    """(major, minor, patch) of blastn on PATH, or None if it can't be determined."""
    try:
        result = subprocess.run(['blastn', '-version'], capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        return None
    match = re.search(r'blastn:\s*(\d+)\.(\d+)\.(\d+)', result.stdout)
    return tuple(int(x) for x in match.groups()) if match else None


def check_blast_db_version_support(blast_prefix):
    """
    An error message if the blast db at blast_prefix is in BLAST db format v5
    (marked by a <prefix>.ndb / .njs file; makeblastdb >= 2.10 writes v5 by
    default, so every current locidex db is v5) but blastn on PATH is too old
    to read it - which otherwise fails mid-run with "Not a valid version 4
    database". None if there's no problem (or the version can't be checked).
    """
    is_v5 = any(os.path.isfile(f"{blast_prefix}{ext}") for ext in ('.ndb', '.njs'))
    if not is_v5:
        return None
    version = get_blastn_version()
    if version is None or version[:2] >= BLAST_DB_V5_MIN_VERSION:
        return None
    found = '.'.join(str(x) for x in version)
    needed = '.'.join(str(x) for x in BLAST_DB_V5_MIN_VERSION)
    return (
        f"The blast db at {blast_prefix} is in BLAST db format v5, which needs blastn >= {needed}, "
        f"but blastn on PATH is {found}. Upgrade blast (e.g. conda install -c bioconda 'blast>={needed}')."
    )


_SEQ_EXTENSIONS = ('.fastq', '.fq', '.fasta', '.fa', '.fna', '.ffn', '.fas')
_READ1_SUFFIX_RE = re.compile(r'([._-]R?1)(_001)?$')


def derive_sample_id(args):
    """
    The sample id written on every allele profile row: --sample-id if given,
    otherwise derived from the input file name (R1 for reads, else the
    assembly/CDS file) with compression and sequence-file extensions removed,
    and for R1 a trailing read-1 marker (_R1, _R1_001, _1, ...) removed too.
    """
    if getattr(args, 'sample_id', None):
        return args.sample_id

    path = args.R1 or args.assembly or args.cds
    name = os.path.basename(path)
    if name.endswith('.gz'):
        name = name[:-3]
    for ext in _SEQ_EXTENSIONS:
        if name.endswith(ext):
            name = name[:-len(ext)]
            break
    if args.R1:
        name = _READ1_SUFFIX_RE.sub('', name) or name
    return name


def run_command(command):
    """
    Runs a command as a subprocess, and returns the result.

    :param command: The command to run, as a list of args (no shell involved)
    :type command: list
    :return: The result of the command
    :rtype: subprocess.CompletedProcess
    """
    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        logging.error(json.dumps({
            "event_type": "command_failed",
            "command": command,
            "returncode": e.returncode,
            "stdout": e.stdout,
            "stderr": e.stderr,
        }))
        sys.exit(-1)
    except FileNotFoundError as e:
        logging.error(json.dumps({
            "event_type": "command_not_found",
            "command": command,
            "error": str(e),
        }))
        sys.exit(-1)

    return result
