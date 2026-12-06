# core-typer

[![tests](https://github.com/dfornika/core-typer/actions/workflows/tests.yml/badge.svg)](https://github.com/dfornika/core-typer/actions/workflows/tests.yml)

A Core Genome MLST (cgMLST) Typing Tool

core-typer types samples from paired-end reads via [KMA](https://bitbucket.org/genomicepidemiology/kma),
or from an assembly via `blastn` (NCBI BLAST+) after extracting coding sequences
(CDS) with [pyrodigal](https://github.com/althonos/pyrodigal) (pre-extracted CDS
can also be supplied directly). Its allele-calling approach is heavily influenced
by CGE's [cgMLSTFinder](https://bitbucket.org/genomicepidemiology/cgmlstfinder),
and the per-CDS assembly approach mirrors [locidex](https://github.com/phac-nml/locidex).

## Requirements

- Python >= 3.9
- `pyrodigal` (installed automatically as a pip dependency) - used to extract CDS for `--assembly` input
- For read input (`--R1`/`--R2`): [kma](https://bitbucket.org/genomicepidemiology/kma) on `PATH` (not a Python/pip dependency - install separately, e.g. `conda install -c bioconda kma`), and a cgMLST scheme indexed with `kma_index` (produces `<scheme>.name`, `<scheme>.comp.b`, etc.)
- For assembly/CDS input (`--assembly`/`--cds`): NCBI `blastn`/`makeblastdb` on `PATH` (e.g. `conda install -c bioconda blast`; blast+ >= 2.10 is needed for BLAST db format v5, which current `makeblastdb` writes by default and every current locidex db uses - core-typer checks this before running), and a scheme indexed with `makeblastdb -dbtype nucl` (produces `<scheme>.nin`, `<scheme>.nsq`, etc.; large schemes are split into volumes - `<scheme>.00.nin`, ..., plus a `<scheme>.nal` alias - which is fully supported) - see "Assembly / CDS input" below for an important naming requirement
- The two indexes can coexist under the same `--scheme` prefix if you want to support both input modes against one scheme
- Alternatively, `--scheme` can point at a [locidex](https://github.com/phac-nml/locidex) database directory - see "Using a locidex database" below

## Installation

```
pip install -e .
```

## Usage

```
usage: core-typer [-h] [-v] [-t THREADS] [-s SAMPLE_ID] [--allele-format {hash,id}]
                  [--min-identity MIN_IDENTITY] [--min-coverage MIN_COVERAGE]
                  [--duplicate-depth-ratio DUPLICATE_DEPTH_RATIO]
                  [--R1 R1] [--R2 R2] [--assembly ASSEMBLY] [--cds CDS] [--scheme SCHEME]
                  [--tmpdir TMPDIR] [--no-cleanup] [--log-level LOG_LEVEL] [--outdir OUTDIR]

A cgMLST Typing Tool

options:
  -h, --help            show this help message and exit
  -v, --version         show program's version number and exit
  -t THREADS, --threads THREADS
                        Number of CPU threads to use (default: 1)
  -s SAMPLE_ID, --sample-id SAMPLE_ID, -p SAMPLE_ID, --prefix SAMPLE_ID
                        Sample id written to the allele profile (default: derived from the R1,
                        assembly, or CDS file name). -p/--prefix is a deprecated alias.
  --allele-format {hash,id}
                        Allele identifiers in allele_profile.csv: md5 content hashes
                        (locidex/GAS-compatible; requires a hash-prepared scheme) or the
                        scheme's allele ids (default: hash)
  --min-identity MIN_IDENTITY
                        Minimum percent identity (default: 100.0)
  --min-coverage MIN_COVERAGE
                        Minimum percent coverage (default: 100.0)
  --duplicate-depth-ratio DUPLICATE_DEPTH_RATIO
                        For read input, flag a locus as possibly multi-copy when its read depth is at
                        least this many times the genome-wide baseline (default: 1.7)
  --R1 R1               Read 1
  --R2 R2               Read 2
  --assembly ASSEMBLY   Assembly/contigs fasta; CDS are extracted with pyrodigal before typing (alternative to --R1/--R2)
  --cds CDS             Pre-extracted CDS fasta, one record per gene, e.g. from prodigal/prokka/bakta (alternative to --assembly)
  --scheme SCHEME       cgMLST scheme: a core-typer scheme file prefix, or a locidex database directory
  --tmpdir TMPDIR       Temporary directory (default: ./tmp)
  --no-cleanup          Do not cleanup temporary directory
  --log-level LOG_LEVEL
                        Log level (default: info)
  --outdir OUTDIR       Output directory
```

Provide exactly one input: `--R1`/`--R2` (reads, via `kma`), `--assembly` (a genome assembly, via `blastn` on pyrodigal-extracted CDS), or `--cds` (pre-extracted CDS, via `blastn`).

### Read input: two kma passes

Reads are aligned twice:

1. **First pass**, against every allele in the scheme. This picks the closest catalogued allele at each locus and decides `called` vs `divergent`. kma resolves reads that match several templates with its ConClave scheme, which assigns each read to exactly one template. That's what makes exact-allele calling work - the true allele explains the most reads and wins - but for a *new* allele no template matches, and reads covering its variants are often assigned to other catalogued alleles that happen to share those variants. The best template is left with holes: low depth, and bases kma writes in lowercase because they aren't significantly better supported than the alternatives.
2. **Second pass**, against only the best allele of each locus (built on the fly; a few seconds to index). All of a locus's reads now pile onto one template. Its consensus is used for novel alleles, and its per-position base counts (`kma -matrix`) give the read evidence in `allele_calls.csv`. It runs without `-and`, because kma's template significance test assumes a large database and drops genuinely covered loci in a small one.

Novel alleles from reads require the second pass to cover the whole template, a consensus of only uppercase A/C/G/T, and no internal stop codons.

**Duplicate (multi-copy) loci.** The second pass's evidence gives two signals:
- `copy_number`: the locus's median read depth relative to the genome-wide baseline (the median over loci that look single-copy). Identical or near-identical extra copies draw proportionally more reads, so this reads ~2 for two copies and ~3 for three.
- Conflicting positions: where reads from a diverged second copy collapse onto one template, a second base appears at many positions across the locus at about half the reads.

A locus is flagged (`multicopy`, with `multicopy_evidence`) when `copy_number` >= `--duplicate-depth-ratio` (default 1.7) (`depth`), or when conflicts are dense (>= 1 per 200 bp), balanced (median minor-base fraction >= 0.3), spread over at least half the locus, and at normal depth (`mixed_bases`).

How well this works was checked on simulated insertions and on five complete Salmonella genomes (FDA-ARGOS PacBio assemblies with matching Illumina reads, typed against the locidex wgMLST Salmonella db):
- Simulated extra copies were detected for every full-length copy down to 90% identity (40/40) and for three-copy loci (8/8); 85%-identity and half-length copies were mostly missed.
- In the real genomes, 24/30 chromosomal multi-copy loci were flagged. The misses were all distant (80-88% identity) copies whose reads only partly map. 97 of ~20,900 single-copy loci were falsely flagged, 79 of them in one isolate (older HiSeq 2000 data) with a strong coverage gradient.
- Known confounders of `copy_number`: coverage is naturally higher near the replication origin than the terminus in growing cultures (we saw up to ~1.5x), and actively replicating prophages raise local coverage. Plasmid loci read the plasmid's copy number. Treat a flag as evidence to look at, not a call.

On the same five genomes, the second pass produced 13,049 novel allele hashes at 99.1% accuracy against the complete genomes, compared with 8,990 at 99.2% from the first pass alone.

### Assembly / CDS input

Assembly typing is done **per coding sequence (CDS)**, not per whole contig.
core-typer aligns query records against the scheme's per-allele blast db, and a
single cgMLST locus can have thousands of near-identical alleles in that db. If
whole contigs were queried, one locus's alleles would exhaust `blastn`'s
`-max_target_seqs` cap and crowd out every other locus on the contig. Extracting
CDS first - one query record per gene, as [locidex](https://github.com/phac-nml/locidex)
does - confines each query's hits to its own locus's alleles.

- `--assembly` runs `pyrodigal` on the assembly to predict CDS, then blasts them.
- `--cds` skips prediction and blasts a CDS FASTA you supply (one record per gene, e.g. from prodigal/prokka/bakta).

Both require the scheme's combined FASTA to be kept alongside the blast db,
named `<scheme>.fasta` (i.e. use the same path for both `-in` and as the `-out`
prefix's basename):

```
makeblastdb -in scheme_db.fasta -dbtype nucl -out scheme_db
core-typer --assembly assembly.fasta --scheme scheme_db --outdir out
# or, with CDS you extracted yourself:
core-typer --cds cds.fasta --scheme scheme_db --outdir out
```

This requirement exists because `blastdbcmd -entry all` (the obvious way to
list every template already in a blast db) turned out to be unreliable
across blast+ versions for non-accession-style headers like ours - reading
the original FASTA directly is simpler and doesn't depend on it.

`blastn` is run with `-max_target_seqs 50 -evalue 0.0001`: `-evalue` filters
out chance alignments, and `-max_target_seqs` caps how many of the surviving
hits are kept per query (best-scoring first). 50 was chosen empirically as the
smallest cap that reliably returns each CDS's true best allele on a real scheme
(a cap of 10 occasionally dropped it; much larger caps only add borderline
paralogous hits at a large output-size cost).

kma's own assembly/contigs preset (`-asm`) was tried first and rejected:
empirically, against a synthetic scheme it missed 10-15% of loci that were
exact matches to a catalogued allele, for reasons that weren't resolved by
relaxing kma's `-p` or `-mrs`. `blastn` found every exact match reliably in
the same tests, so assembly/CDS input goes through `blastn` instead of `kma`.

Differences from `--R1`/`--R2` mode:
- `depth` is always blank - there's no read-depth concept for an already-assembled contig.
- Novel alleles (`novel_allele_hash`/`novel_alleles.fsa`) come from the sample's own sequence rather than a kma consensus. For a `divergent` locus, core-typer takes the region the best-matching catalogued allele spans, extending the alignment out to the allele's ends, the same way locidex's default (`raw`) extraction delimits a locus. For `--assembly` input that region is cut from the **contig**, using the pyrodigal CDS's position, so an allele whose ends fall outside the predicted CDS (e.g. a different start-codon call) is still recovered whole. For `--cds` input it is cut from the supplied CDS. A hash is only produced when the hit has >= 80% identity and covers >= 80% of the allele (locidex's default thresholds), the region lies within the contig/CDS, and the sequence has no ambiguous bases and no internal stop codons.

For assembly/CDS input, a locus is flagged `multicopy` (`multicopy_evidence`
`multiple_hits`) when distinct CDS match it: `blastn`, unlike kma's
competitive read mapping, reports every hit above its
significance threshold, including several similar catalogued alleles all
matching the same genomic region - core-typer collapses hits that overlap
substantially on the query down to the single best-scoring one before
calling, so a locus with several similar catalogued alleles isn't mistaken
for a multi-copy locus. Distinct CDS matching the same locus (a genuine
duplication) are kept as separate hits.

### Using a locidex database

`--scheme` also accepts a [locidex](https://github.com/phac-nml/locidex)
database directory (one containing `config.json`, `meta.json` and
`blast/nucleotide/`), e.g. from
[locidex-databases](https://github.com/phac-nml/locidex-databases):

```
core-typer --assembly assembly.fasta --scheme locidex-databases/db/wgmlst_salmonella --outdir out
core-typer --R1 R1.fastq.gz --R2 R2.fastq.gz --scheme locidex-databases/db/wgmlst_salmonella --outdir out
```

- Loci, allele ids and allele hashes come from the db's `meta.json` (`locus_name`, `locus_uid`, `dna_seq_hash`); the blast db and FASTA are the db's own `blast/nucleotide/nucleotide.*`. No scheme preparation is needed, and hash-based profiles use the same hashes as locidex itself.
- locidex dbs don't include a kma index, so the first **read** run against a db builds one with `kma_index` from the db's nucleotide FASTA, under `<db>/kma/`, and later runs reuse it. If the db directory isn't writable, the index is built in the run's `--tmpdir` instead (rebuilt every run).
- Calling still uses core-typer's own `--min-identity`/`--min-coverage` thresholds, not the per-locus thresholds stored in `meta.json`.
- A db's `cgmlst.loci.txt` (if present) lists its core loci; it can be passed directly to `core-typer merge --loci` (a leading `locus_name`/`locus_id` header line is skipped) to build a core-genome matrix from wgMLST profiles.

## Output files

Calling an allele requires `query_identity` (mismatches within the aligned
region) and `template_coverage` (how much of the template was assembled) to
both meet `--min-identity`/`--min-coverage` - not `template_identity`, which
conflates the two into one number and can't tell you which one failed. This
matches CGE cgMLSTFinder's approach.

- `allele_calls.csv` - the per-locus evidence behind the profile, one row per locus in the scheme. Fields that don't apply to the input type are blank (e.g. `depth` for assemblies, `evalue`/location for reads):
  - `sample_id`, `locus_id`
  - `allele`: the value written to `allele_profile.csv` for this locus (per `--allele-format`), so the two files can be joined
  - `call_status`: `called` (best hit met `--min-identity`/`--min-coverage`), `divergent` (a hit was found but didn't meet the thresholds), or `no_hit` (no reads mapped to / no CDS matched this locus at all)
  - `novel_allele_status`: for a `divergent` locus, whether its observed sequence became a novel allele hash (`hashed`) or why not:
    - `low_identity` / `low_coverage`: the best hit was below the novel-allele thresholds (reads: full template coverage in the second kma pass; assembly/CDS: >= 80% identity and coverage)
    - `no_sequence`: no observed sequence was available (no kma consensus, or the CDS wasn't found)
    - `incomplete`: the allele region runs off the end of the contig/CDS
    - `ambiguous_bases`: the observed sequence has bases other than uppercase A/C/G/T - for reads this includes lowercase bases, which kma writes when a base isn't significantly better supported than the alternatives (very low depth or conflicting reads)
    - `internal_stop`: the observed sequence has an internal stop codon

    Blank for `called` and `no_hit` loci.
  - `allele_id`: the called allele id, or `-` if not `called`
  - `closest_allele_id` / `closest_allele_hash`: the allele id (and, for hash-prepared schemes, md5 hash - see below) of the best-scoring hit regardless of call_status - for `divergent` loci this is the nearest known allele; blank for `no_hit`
  - `novel_allele_hash`: the md5 hash of the sample's own observed sequence, for loci with `novel_allele_status` `hashed` - a candidate new allele, also written to `novel_alleles.fsa`. See "Assembly / CDS input" above for how the sequence is recovered from assemblies.
  - `multicopy`, `multicopy_evidence`: whether the locus may be present in more than one copy, and why - `depth` and/or `mixed_bases` for reads, `multiple_hits` for assembly/CDS (see "Read input: two kma passes" and "Assembly / CDS input")
  - `copy_number` (reads): the locus's median second-pass read depth relative to the genome-wide baseline
  - `query_identity`, `template_identity`, `template_coverage`, `query_coverage` (reads), `depth` (reads), `score`, `evalue` (assembly/CDS), `template_length`: from the best-scoring hit
  - `read_depth`, `min_read_depth`, `low_depth_positions` (< 5 reads), `conflict_positions`, `median_conflict_minor_fraction`, `conflict_span`, `consensus_coverage` (reads): second-pass evidence. Depth summaries skip 20 bp at each end; a conflict is a position with >= 10 reads where the second most common base (or a gap) has >= 20% of them; `conflict_span` is the fraction of the locus between the first and last conflict; `consensus_coverage` is the second pass's template coverage
  - `observed_length`, `ambiguous_bases`, `internal_stops`: about the observed sequence, when one was recovered for a `divergent` locus
  - `num_hits`: number of candidate templates found for this locus in the first pass (for reads, other catalogued alleles that drew some reads; for assembly/CDS, distinct CDS). Only the best-scoring hit is called.
  - `query_seqid`, `source_seqid`, `source_start`, `source_end`, `source_strand` (assembly/CDS): the matching CDS, and where the locus lies - on the contig for `--assembly`, on the CDS for `--cds` - as 1-based inclusive coordinates spanning the full closest allele, and the strand the allele reads on. Coordinates can fall outside the sequence when the allele runs off its end (`incomplete`).
- `novel_alleles.fsa` - FASTA of the observed sequence for each locus with a `novel_allele_hash`. Headers are `>locus_id|hash` (unique per distinct allele, so FASTAs from many samples can be concatenated and deduplicated by id) followed by `key=value` evidence: `sample_id`, `closest_allele_id`, `closest_allele_hash`, `query_identity`, `template_coverage`, `length`, `depth` (reads), `internal_stops`, `ambiguous_bases`, and `location=seqid:start-end(strand)` (assembly/CDS). Empty if there are none.
- `rejected_novel_alleles.fsa` - for troubleshooting: the observed sequences of `divergent` loci that were recovered but not accepted as novel alleles (`ambiguous_bases`, `internal_stop`), in the same format plus `status=<novel_allele_status>`. The hash in the id is the sequence's own md5 (what locidex would report for it, e.g. in its non-conservative modes), but it isn't used in the profile.
- `allele_profile.csv` - a "tall" profile, one row per locus in the scheme (scheme order), with columns `sample_id,locus_id,allele`. Every locus gets a row, so each file carries the full locus set. Use `core-typer merge` to combine many samples' profiles into the wide matrix profile_dists / GAS expect (see "Merging profiles" below). The `allele` value depends on `--allele-format`:
  - `hash` (default): md5 content hashes, the allele identifiers [locidex](https://github.com/phac-nml/locidex), profile_dists and [GAS](https://github.com/phac-nml/genomic_address_service) use. A `called` locus reports its catalogued allele's hash (`closest_allele_hash`); a `divergent` locus with a `novel_allele_hash` reports that hash, so a new allele still contributes to profile distances instead of becoming missing data; anything else is `-`. Requires a hash-prepared scheme (see "Hash-based allele identifiers" below) - core-typer checks this before aligning and exits with an error if the scheme has no hashes. Note that with `--min-identity`/`--min-coverage` below 100, a `called` locus reports the hash of the catalogued allele it was called as, not of the sample's own observed sequence.
  - `id`: the scheme's own allele ids - `allele_id` if `called`, otherwise `-` (novel alleles have no id).
  - `sample_id` is `--sample-id` if given, otherwise derived from the input file name: R1 for reads (with sequence/compression extensions and a trailing read-1 marker such as `_R1`, `_R1_001` or `_1` removed), or the assembly/CDS file name without its extensions.
- `qc.csv` - `num_loci`, `num_called_alleles`, `num_divergent`, `num_no_hit`, `num_possible_multicopy_loci` (loci flagged `multicopy`), `percent_called`, `mean_depth`, `stdev_depth` (`mean_depth`/`stdev_depth` are computed over loci with any hit - `called` or `divergent` - since `no_hit` loci have no depth measurement), `baseline_read_depth` (reads only: the depth that `copy_number` is relative to - the median `read_depth` over loci that look single-copy; empty for assembly/CDS input)
- `minor_base_fractions.csv` - reads only. A genome-wide histogram, as a contamination check: for every well-covered position (>= 10 reads, more than 20 bp from either end of its locus) in the second-pass alignment, the share of reads carrying the second most common base, in 0.01-wide bins from 0 to 0.5 (columns `bin_start,bin_end,positions`). A pure isolate puts nearly all positions in the lowest bins (sequencing error); a second strain mixed in at fraction *f* adds a bump near *f* across many positions.
- `blast_hits.tsv` - the raw `blastn` hit table (outfmt 6, with a column header), copied from the tmp directory so it stays reviewable after cleanup. `--assembly`/`--cds` runs only.
- `run_metadata.json` - provenance for the run: `sample_id`, `input_type`, the command line, start/finish times and duration, tool versions (core-typer, python, kma or blastn, pyrodigal), the inputs (path, size and md5), the scheme (path, type, number of loci, md5 of its FASTA, and for a locidex db its `config.json`), all other parameters, a summary (the `qc.csv` stats plus counts of each `novel_allele_status`), and the paths of the output files.

### Merging profiles for profile_dists / GAS

`core-typer merge` combines tall `allele_profile.csv` files from many samples
into one wide, tab-separated sample x locus matrix - the input format for
[profile_dists](https://github.com/phac-nml/profile_dists) and, via its
distance matrix, [GAS](https://github.com/phac-nml/genomic_address_service):

```
core-typer merge sample1/allele_profile.csv sample2/allele_profile.csv -o merged.tsv
# or, for many samples, list the files one per line:
core-typer merge --input-list profiles.txt -o merged.tsv

profile_dists -q merged.tsv -r merged.tsv -o dists -d hamming
gas mcluster -i dists/results.text -o clusters -t 10,5,0
```

- Columns are the union of all loci across the inputs, in first-seen order (scheme order for core-typer output against one scheme). Inputs don't have to share a locus set - e.g. wgMLST/accessory loci, or profiles from different scheme versions - and a locus a sample has no row for is written as `-`, which profile_dists treats as missing.
- `--loci <file>` (one locus per line; a leading `locus_name`/`locus_id` header line is skipped) fixes the columns and their order instead - useful to keep query and reference matrices aligned, or to restrict to a core locus set. Listed loci found in no input are written as all `-`; unlisted loci are dropped.
- Each sample must come from exactly one input file, with at most one row per locus; inputs are fully validated before anything is written. An input file may hold more than one sample (e.g. an already-concatenated tall file).
- Output goes to stdout unless `-o` is given. Memory use is bounded by the largest single input file, not by the size of the merged matrix.

### QC report

`core-typer report` writes one self-contained HTML file (no network access
needed) summarizing any number of core-typer output directories, to help pick
out poor-quality samples and see where thresholds sit relative to the data:

```
core-typer report results/sample1 results/sample2 -o report.html
# a folder of output directories works too (searched one level down):
core-typer report results/ -o report.html
```

- **Batch overview** - one sortable row per sample: loci typed, the share of hit loci that were typed, baseline read depth, copy-number spread (IQR), share of loci with conflicting positions, share of mixed positions (from `minor_base_fractions.csv`), multi-copy flags and rejected novel alleles. Values far from the rest of the batch (robust z-score >= 3.5, median/MAD; needs >= 4 samples) are marked as outliers.
- **Sample detail** - for the selected sample: locus outcomes (called, novel, each rejection reason, absent); the copy-number distribution with the depth-flag threshold; the minor-base fraction histogram; and a conflict map (copy number vs conflicts per bp for every locus with conflicts or a flag, with the duplicate-flag regions shaded). Histograms and the conflict map have a linear/log toggle; every chart has hover tooltips and a data table.
- The read-evidence charts need read input; assembly/CDS runs show the batch metrics and locus outcomes only. Output directories from before `minor_base_fractions.csv` / `baseline_read_depth` were added still load, with those values blank.

### Hash-based allele identifiers

`scripts/prepare_cgmlst_scheme.py` rewrites a cgmlst.org-style per-locus
FASTA download into one combined FASTA (suitable as input for both
`kma_index` and `makeblastdb`), with headers of the form
`<locus_id>_<allele_id>_<md5_hash>` (the md5 is of the allele's own
sequence, normalized the same way [locidex](https://github.com/phac-nml/locidex)
does it - lowercased, with `-` gaps removed - so the same allele has the same
hash in core-typer and locidex profiles). Schemes prepared before this
normalization was introduced carry uppercase-sequence hashes and should be
re-prepared and re-indexed. This lets `closest_allele_hash` show up in `allele_calls.csv` for
called/divergent loci, so an allele can be cross-referenced by its content
hash regardless of ID/numbering differences between schemes or tools. It is
also required for the default hash-based `allele_profile.csv`
(`--allele-format hash`). core-typer's parsers detect this hash suffix
automatically and fall back cleanly to plain `<locus_id>_<allele_id>`
schemes that don't have one - run those with `--allele-format id`.

## Testing

GitHub Actions (`.github/workflows/tests.yml`) runs the full suite - including
the `kma`/`wgsim` integration tests, installed via bioconda in CI - on every
push/PR to `main`.

Unit tests (no `kma`/`blastn` required) cover the parsers, allele-calling, and QC logic:

```
pytest tests/ -v
```

`tests/test_integration.py` (reads via `kma`) and
`tests/test_integration_assembly.py` (assembly via `blastn`) run core-typer
end-to-end against a small synthetic cgMLST scheme with a known
ground-truth allele profile. Each is skipped automatically unless its
required tools (`kma`/`kma_index`/`wgsim`, or `blastn`/`makeblastdb`,
respectively) are on `PATH`.

### Validation / threshold exploration

`scripts/synthetic_scheme.py` generates a tiny synthetic scheme (random loci,
a few SNP-derived alleles each) plus a "true genome" FASTA with a known
allele profile - no real scheme data needed. `scripts/simulate_reads.py`
wraps `wgsim` to simulate paired-end reads from that genome at a chosen depth
and error rate. Together they're useful for characterizing how
`--min-identity`/`--min-coverage` and sequencing depth affect `percent_called`
and failure modes, independent of any real scheme:

```
python3 scripts/synthetic_scheme.py --outdir /tmp/scheme --num-loci 20 --alleles-per-locus 3
kma_index -i /tmp/scheme/scheme.fasta -o /tmp/scheme/scheme_db
python3 scripts/simulate_reads.py --genome-fasta /tmp/scheme/true_genome.fasta --outdir /tmp/reads --depth 30 --error-rate 0.02
core-typer --R1 /tmp/reads/R1.fastq --R2 /tmp/reads/R2.fastq --scheme /tmp/scheme/scheme_db --outdir /tmp/out
```