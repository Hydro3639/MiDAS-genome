# Extract rRNA genes and operons

This workflow uses the outputs of
[genome_quality_classification](../genome_quality_classification/).
It extracts length-qualified 5S, 16S and 23S rRNA sequences, identifies linked
16S-23S-5S operons and writes one summary row for every input genome.

Requirements are Bash and Python 3.7 or later with its standard library, on Linux/macOS.

## Run

Set `QC_DIR` in `config.sh` to the `OUTDIR` used for
`genome_qc_pipeline.sh`, then run from this directory:

```bash
bash extract_rrna.sh
```

The script reads the `config.sh` beside it unless `--config` names another
file. Paths can also be supplied on the command line, which works from any
directory:

```bash
bash /path/to/rrna_gene_extraction/extract_rrna.sh \
  --qc-dir /path/to/genome_qc_output \
  --output /path/to/rrna_extracted
```

Run `bash extract_rrna.sh --help` for all options. Without `--output` (by default), results
are written to `rrna_extracted/` beside the configuration file.

Command-line paths use the launch directory. Configuration paths use the
directory containing that configuration file. Relative FASTA paths inside
`genomes.tsv` use the manifest's directory. The supplied QC workflow normally
writes absolute FASTA paths. For moved genomes, provide an updated manifest
through `GENOME_MANIFEST`.

The four input files are:

| Path below QC_DIR | Required columns |
| --- | --- |
| `work/genomes.tsv` | `genome, path` |
| `work/gtdb_domain.tsv` | `genome, domain` |
| `results/rna/rna_summary.tsv` | `genome, gtdb_domain, rrna_hit_count` |
| `results/rna/rrna_hits.tsv` | `genome, predictor, rrna_type, contig, start, end, strand, length_bp, contig_length_bp, truncated, partial` (Bakta/Barrnap coordinates and flags written by the QC workflow) |

Individual paths can be supplied through `GENOME_MANIFEST`, `DOMAIN_MAP`,
`RNA_SUMMARY` and `RRNA_HITS` in the configuration. `QC_DIR` is then needed
only for the files that are not set individually.

Inputs prepared outside the QC workflow must also meet these conditions:

- Domains are `Bacteria`, `Archaea` or `Unknown`.
- In `rrna_hits.tsv`, `predictor` is `Bakta` or `Barrnap`, `rrna_type` is
  `5S`, `16S` or `23S`, `strand` is `+` or `-`, and `truncated` and `partial`
  are `0` or `1`.
- The manifest, domain map and RNA summary list the same genome IDs, and each
  genome has exactly `rrna_hit_count` rows in the hit table.

## Configure lengths and gaps

All length and gap boundaries are inclusive. The defaults are the rRNA length
rule used for Fig. 1d and Fig. S3 of the manuscript.

```bash
RRNA_5S_MIN_BP=80
RRNA_16S_MIN_BP_BACTERIA=1200
RRNA_16S_MIN_BP_ARCHAEA=900
RRNA_23S_MIN_BP=1900
OPERON_MIN_GAP_BP=0
OPERON_MAX_GAP_BP=5000
```

Unknown-domain 16S calls use `RRNA_16S_MIN_BP_UNKNOWN`. Its default follows the
bacterial cutoff. Set this variable explicitly to use a different cutoff.
A gene-length cutoff of zero accepts every positive-length annotated call.

A gap is the number of bases between two adjacent genes. Two genes separated by
exactly 5,000 bp pass the default gap rule. A gap of 5,001 bp fails. The
minimum applies to both adjacent gaps, as does the maximum. Gaps cannot be
negative, so overlapping genes never form an operon.

With the supplied `config.sh`, each setting can also be given as an environment
variable, for example `OPERON_MAX_GAP_BP=3000 bash extract_rrna.sh`.
`PYTHON_BIN` selects the Python executable.

## Sequence and operon selection

Calls from [Bakta](https://github.com/oschwengers/bakta) and [Barrnap](https://github.com/tseemann/barrnap)
are grouped by genome, contig, strand and rRNA type. Overlapping calls are then
merged by complete linkage: a call joins a group only if it overlaps every call
already in the group by at least 80% of the shorter call. This threshold is
fixed. Each group is represented by its longest unflagged call, or by its
longest call when all calls are flagged.

Individual-gene extraction considers all predictions meeting the relevant
length cutoff, including flagged predictions. The `unflagged` column records
their status.

A putatively intact operon requires consecutive deduplicated 16S–23S–5S loci
on the same contig and strand, ordered in the direction of transcription.
Each representative locus must meet its length cutoff and have at least one
prediction with `partial=0` and `truncated=0`. Both adjacent gaps must meet
the configured limits. Adjacency is evaluated before length filtering, so
removing a short rRNA call cannot create a new operon.

Coordinates are 1-based inclusive. Minus-strand sequences are reverse-
complemented. Operon FASTAs contain the contiguous genomic span, including
the two intergenic regions. Contigs are treated as linear: operons that span
the origin of a circular contig are not detected, and an rRNA call whose start
is greater than its end stops the run with an error.

## Outputs

| File | Content |
| --- | --- |
| `rrna_genes.tsv` | Qualifying gene copies, coordinates, lengths, predictor provenance and flags |
| `rrna_operons.tsv` | Operon coordinates, component gene IDs and both intergenic gaps |
| `rrna_summary.tsv` | Per-genome gene counts, presence flags and intact-operon counts |
| `rRNA_5S.fna`, `rRNA_16S.fna`, `rRNA_23S.fna` | Extracted qualifying gene sequences |
| `rRNA_operons.fna` | Extracted operon spans |
| `run_summary.json` | Applied parameters, inputs and aggregate counts |

Gene counts and presence flags in `rrna_summary.tsv` include flagged (partial
or truncated) predictions that meet the length cutoff. To count only copies
supported by an unflagged prediction, filter `rrna_genes.tsv` on `unflagged`
equal to 1.

FASTA identifiers encode the genome, feature type, contig, coordinates and
strand, for example `>MAG01|16S|contig_12|1001-2500|+ length_bp=1500`. They
match `locus_id` or `operon_id` in the corresponding table. Characters such as
`:` or `|` in genome or contig IDs are percent-encoded (`%3A`, `%7C`).
An input genome without qualifying genes still receives a zero-count summary
row.

Set `WRITE_FASTA=0` in `config.sh` to produce the tables without opening genome FASTAs.
This also permits coordinate-based analyses when the original genome paths
are unavailable.

The workflow checks genome IDs, domains, annotation counts, coordinates and
sequence lengths. Outputs are prepared in a temporary directory and then
published together. A failed extraction retains the previous completed
outputs. A file lock prevents concurrent writes to the same output directory.
Repeating a run replaces its managed output files, including removal of
previous FASTAs when switching to tables-only mode.
