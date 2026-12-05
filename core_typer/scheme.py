"""
Scheme resolution: --scheme can be either

  - a file prefix for a core-typer-prepared scheme: <prefix>.name/.comp.b
    (kma index, for reads) and/or <prefix>.nin/... + <prefix>.fasta (blast
    db, for assembly/CDS), with template names "<locus>_<allele>[_<md5>]"; or

  - a locidex database directory (https://github.com/phac-nml/locidex):
    config.json, meta.json and blast/nucleotide/nucleotide{.fasta,.nin,...}.
    Its blast/FASTA sequence ids are bare integers (seq_id); meta.json maps
    each to its locus_name, locus_uid (allele id) and dna_seq_hash. locidex
    databases don't ship a kma index, so for read input one is built from
    the db's nucleotide FASTA on first use (see ensure_kma_index).

Either way, the rest of core-typer sees the same interface: the aligner db
path, the scheme's locus ids in order, and a template-name parser returning
(locus_id, allele_id, allele_hash).
"""
import json
import logging
import os

from . import parsers
from . import utils

logger = logging.getLogger(__name__)

LOCIDEX_CONFIG = "config.json"
LOCIDEX_META = "meta.json"
LOCIDEX_KMA_SUBDIR = "kma"


def is_locidex_db(path):
    """True if path is a locidex database directory (has config.json and meta.json)."""
    return (
        os.path.isdir(path)
        and os.path.isfile(os.path.join(path, LOCIDEX_CONFIG))
        and os.path.isfile(os.path.join(path, LOCIDEX_META))
    )


def locidex_nucleotide_prefix(db_dir):
    """
    The blast db prefix of a locidex db's nucleotide database:
    <db>/blast/<name>/<name>, where <name> is config.json's
    nucleotide_db_name (default "nucleotide"). Its FASTA sits alongside as
    <prefix>.fasta.
    """
    name = "nucleotide"
    try:
        with open(os.path.join(db_dir, LOCIDEX_CONFIG)) as f:
            name = json.load(f).get("nucleotide_db_name") or name
    except (OSError, ValueError):
        pass
    return os.path.join(db_dir, "blast", name, name)


def kma_index_is_complete(prefix):
    """
    True if a kma index exists at prefix and wasn't truncated. A kma_index
    run that gets OOM-killed while finalizing leaves a 0-byte .comp.b next to
    otherwise-populated files; kma then fails at runtime with a bare
    "Reading error.", so treat that as missing.
    """
    comp_b = f"{prefix}.comp.b"
    return (
        os.path.isfile(f"{prefix}.name")
        and os.path.isfile(comp_b)
        and os.path.getsize(comp_b) > 0
    )


def load_locidex_meta(db_dir):
    """
    Read a locidex db's meta.json into a template map and locus order.

    :return: (template_map, locus_ids) - template_map maps the blast/FASTA
        sequence id (str(seq_id)) to (locus_name, allele_id, dna_seq_hash),
        with allele_id taken from locus_uid; locus_ids are locus names in
        order of first appearance.
    :rtype: tuple[dict[str, tuple[str, str, str | None]], list[str]]
    """
    with open(os.path.join(db_dir, LOCIDEX_META)) as f:
        # meta.json contains bare NaN values (pandas output); Python's json
        # module accepts those by default.
        meta = json.load(f)["meta"]

    template_map = {}
    locus_ids = {}
    for key, record in meta.items():
        seq_id = str(record.get("seq_id", key))
        locus_name = str(record["locus_name"])
        locus_uid = record.get("locus_uid")
        if isinstance(locus_uid, float) and locus_uid.is_integer():
            locus_uid = int(locus_uid)
        allele_id = str(locus_uid) if locus_uid is not None else seq_id
        allele_hash = record.get("dna_seq_hash") or None
        template_map[seq_id] = (locus_name, allele_id, allele_hash)
        locus_ids.setdefault(locus_name, None)
    return template_map, list(locus_ids)


class Scheme:
    """
    A resolved --scheme. Use resolve_scheme() to build one.

    Attributes:
      path: the --scheme value as given
      is_locidex: whether it's a locidex database directory
      blast_db: blast db prefix (for -db)
      fasta: the scheme's combined FASTA (all alleles)
      kma_db: kma index prefix (for -t_db); for a locidex db this may not
        exist yet - see ensure_kma_index
      has_allele_hashes: whether templates carry allele hashes (always True
        for a locidex db; for a prefix scheme, None until checked)
    """

    def __init__(self, path, is_locidex, blast_db, fasta, kma_db, template_map=None, locus_ids=None):
        self.path = path
        self.is_locidex = is_locidex
        self.blast_db = blast_db
        self.fasta = fasta
        self.kma_db = kma_db
        self._template_map = template_map
        self._locus_ids = locus_ids

    def parse_template(self, template):
        """(locus_id, allele_id, allele_hash) for an aligner template/subject name."""
        if self._template_map is not None:
            try:
                return self._template_map[template]
            except KeyError:
                raise ValueError(f"Template '{template}' not found in locidex db meta.json ({self.path})")
        return parsers.parse_template_name(template)

    def locus_ids(self, is_blast):
        """All locus ids in the scheme, in scheme order."""
        if self._locus_ids is not None:
            return self._locus_ids
        if is_blast:
            return parsers.parse_locus_names_from_fasta(self.fasta)
        return parsers.parse_locus_names(f"{self.kma_db}.name")


def resolve_scheme(path, load_meta=True):
    """
    Resolve a --scheme value to a Scheme. For a locidex db, meta.json is
    loaded unless load_meta is False (validation only needs the paths).
    """
    if is_locidex_db(path):
        blast_db = locidex_nucleotide_prefix(path)
        kma_db = os.path.join(path, LOCIDEX_KMA_SUBDIR, os.path.basename(blast_db))
        template_map, locus_ids = load_locidex_meta(path) if load_meta else (None, None)
        return Scheme(path, True, blast_db, f"{blast_db}.fasta", kma_db, template_map, locus_ids)
    return Scheme(path, False, path, f"{path}.fasta", path)


def ensure_kma_index(scheme, fallback_dir):
    """
    Return a usable kma index prefix for scheme, building one if needed.

    Only locidex dbs are built automatically (prefix schemes must be indexed
    by the user, as before). The index goes in <db>/kma/ so later runs reuse
    it; if the db directory isn't writable, it's built under fallback_dir
    (e.g. the run's tmp directory) for this run only.

    :return: kma index prefix
    :rtype: str
    """
    if kma_index_is_complete(scheme.kma_db) or not scheme.is_locidex:
        return scheme.kma_db

    index_dir = os.path.dirname(scheme.kma_db)
    try:
        os.makedirs(index_dir, exist_ok=True)
        writable = os.access(index_dir, os.W_OK)
    except OSError:
        writable = False
    if writable:
        prefix = scheme.kma_db
        logger.info(f"No kma index for locidex db yet; building one (reused by later runs): {prefix}")
    else:
        os.makedirs(fallback_dir, exist_ok=True)
        prefix = os.path.join(fallback_dir, os.path.basename(scheme.kma_db))
        logger.warning(f"locidex db directory not writable; building a kma index for this run only: {prefix}")

    utils.run_command(["kma_index", "-i", scheme.fasta, "-o", prefix])
    if not kma_index_is_complete(prefix):
        logger.error(f"kma_index did not produce a complete index at {prefix} (0-byte or missing .comp.b - out of memory?)")
        raise SystemExit(1)
    return prefix
