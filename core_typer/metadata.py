"""
Run metadata (provenance) written alongside each typing run's results:
what was run, on what inputs, against which scheme, with which tool
versions and parameters, and a summary of the outcome. Written as JSON
(run_metadata.json) since it's naturally nested and read by machines more
than people; the per-locus results themselves stay in flat CSV/FASTA files.
"""
import datetime
import hashlib
import json
import logging
import os
import platform
import subprocess
import sys

from . import __version__

logger = logging.getLogger(__name__)

RUN_METADATA_SCHEMA_VERSION = 1


def utc_now():
    return datetime.datetime.now(datetime.timezone.utc)


def md5_file(path, chunk_size=1 << 20):
    """md5 of a file's contents, or None if it can't be read."""
    md5 = hashlib.md5()
    try:
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(chunk_size), b""):
                md5.update(chunk)
    except OSError:
        return None
    return md5.hexdigest()


def describe_file(path, checksum=True):
    """Path, size and (optionally) md5 of an input file, or None if path is None."""
    if path is None:
        return None
    description = {"path": os.path.abspath(path)}
    try:
        description["size_bytes"] = os.path.getsize(path)
    except OSError:
        description["size_bytes"] = None
    if checksum:
        description["md5"] = md5_file(path)
    return description


def _first_line_of_output(command):
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    for line in (result.stdout + result.stderr).splitlines():
        if line.strip():
            return line.strip()
    return None


def tool_versions(is_blast, is_assembly):
    """Versions of the external tools/libraries this run used."""
    versions = {
        "core_typer": __version__,
        "python": platform.python_version(),
    }
    if is_blast:
        versions["blastn"] = _first_line_of_output(["blastn", "-version"])
        if is_assembly:
            try:
                import pyrodigal
                versions["pyrodigal"] = pyrodigal.__version__
            except ImportError:
                versions["pyrodigal"] = None
    else:
        versions["kma"] = _first_line_of_output(["kma", "-v"])
    return versions


def describe_scheme(scheme, num_loci):
    """
    The scheme/db used. For a locidex db its config.json is included as-is
    (db name, version, date, ...); the md5 of the scheme FASTA identifies
    the exact allele set either way.
    """
    description = {
        "path": os.path.abspath(scheme.path),
        "type": "locidex" if scheme.is_locidex else "core-typer",
        "num_loci": num_loci,
        "fasta": describe_file(scheme.fasta) if os.path.isfile(scheme.fasta) else None,
    }
    if scheme.is_locidex:
        try:
            with open(os.path.join(scheme.path, "config.json")) as f:
                description["locidex_config"] = json.load(f)
        except (OSError, ValueError):
            description["locidex_config"] = None
    return description


def novel_allele_status_counts(allele_calls):
    counts = {}
    for allele_call in allele_calls:
        status = allele_call.get("novel_allele_status")
        if status is not None:
            counts[status] = counts.get(status, 0) + 1
    return dict(sorted(counts.items()))


def build_run_metadata(args, sample_id, scheme, num_loci, started_at, finished_at, qc_stats, allele_calls, outputs,
                       checksum_inputs=True):
    """
    Assemble the run metadata dict.

    :param args: Parsed command-line arguments
    :param sample_id: The run's sample id
    :param scheme: The resolved scheme.Scheme
    :param num_loci: Number of loci in the scheme
    :param started_at / finished_at: timezone-aware datetimes
    :param qc_stats: From qc.calculate_qc_stats
    :param allele_calls: Allele calls after novel-allele extraction
    :param outputs: Output name -> path, for the files this run wrote
    :param checksum_inputs: Whether to md5 the input sequence files
    :rtype: dict
    """
    is_blast = bool(args.assembly or args.cds)
    if args.assembly:
        input_type = "assembly"
    elif args.cds:
        input_type = "cds"
    else:
        input_type = "reads"
    inputs = {
        name: describe_file(path, checksum=checksum_inputs)
        for name, path in (("R1", args.R1), ("R2", args.R2), ("assembly", args.assembly), ("cds", args.cds))
        if path is not None
    }
    parameters = {
        key: value for key, value in sorted(vars(args).items())
        if key not in ("R1", "R2", "assembly", "cds", "scheme", "outdir", "tmpdir")
    }
    return {
        "schema_version": RUN_METADATA_SCHEMA_VERSION,
        "sample_id": sample_id,
        "input_type": input_type,
        "command_line": sys.argv,
        "started_at": started_at.isoformat(timespec="seconds"),
        "finished_at": finished_at.isoformat(timespec="seconds"),
        "duration_seconds": round((finished_at - started_at).total_seconds(), 1),
        "tool_versions": tool_versions(is_blast, bool(args.assembly)),
        "inputs": inputs,
        "scheme": describe_scheme(scheme, num_loci),
        "parameters": parameters,
        "summary": {
            **qc_stats,
            "novel_allele_status_counts": novel_allele_status_counts(allele_calls),
        },
        "outputs": {name: os.path.abspath(path) for name, path in outputs.items()},
    }


def write_run_metadata(run_metadata, path):
    with open(path, "w") as f:
        json.dump(run_metadata, f, indent=2)
        f.write("\n")
