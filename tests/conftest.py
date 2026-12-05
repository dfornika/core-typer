import os
import sys

SCRIPTS_DIR = os.path.join(os.path.dirname(__file__), "..", "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)


def make_locidex_db(scheme_records, db_dir, build_blast=True):
    """
    Write a minimal locidex-format database from (header, sequence) records
    with "<locus>_<allele>" headers: config.json, meta.json (seq_id ->
    locus_name/locus_uid/dna_seq_hash) and blast/nucleotide/nucleotide.fasta
    with bare integer seq ids and lowercase sequences, as locidex builds it.
    Optionally runs makeblastdb on it.

    :return: dict mapping (locus_id, allele_id) -> dna_seq_hash
    """
    import hashlib
    import json
    import subprocess

    nucl_dir = os.path.join(db_dir, "blast", "nucleotide")
    os.makedirs(nucl_dir, exist_ok=True)
    meta = {}
    hashes = {}
    with open(os.path.join(nucl_dir, "nucleotide.fasta"), "w") as f:
        for seq_id, (header, seq) in enumerate(scheme_records):
            locus_id, allele_id = header.rsplit("_", 1)
            dna = seq.lower().replace("-", "")
            dna_hash = hashlib.md5(dna.encode()).hexdigest()
            hashes[(locus_id, allele_id)] = dna_hash
            meta[str(seq_id)] = {
                "seq_id": seq_id, "locus_name": locus_id, "locus_name_alt": header,
                "locus_product": float("nan"), "locus_uid": int(allele_id),
                "dna_seq_len": len(dna), "dna_seq_hash": dna_hash,
            }
            f.write(f">{seq_id}\n{dna}\n")
    with open(os.path.join(db_dir, "meta.json"), "w") as f:
        json.dump({"info": {"num_seqs": len(meta), "is_cds": True}, "meta": meta}, f)
    with open(os.path.join(db_dir, "config.json"), "w") as f:
        json.dump({"db_name": "test", "is_nucl": True, "is_prot": False, "nucleotide_db_name": "nucleotide"}, f)
    if build_blast:
        subprocess.run(
            ["makeblastdb", "-in", os.path.join(nucl_dir, "nucleotide.fasta"), "-dbtype", "nucl",
             "-out", os.path.join(nucl_dir, "nucleotide")],
            check=True, capture_output=True, text=True,
        )
    return hashes
