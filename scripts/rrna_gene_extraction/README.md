# Extract rRNA genes and operons

This workflow uses the outputs of
[genome_quality_classification](https://github.com/Hydro3639/MiDAS-genome/tree/main/scripts/genome_quality_classification).
It extracts length-qualified 5S, 16S and 23S rRNA sequences, identifies linked
16S-23S-5S operons and writes one summary row for every input genome.

Requirements are Bash and Python 3.7 or later with its standard library, on Linux/macOS.

## Run

Set `QC_DIR` in `config.sh` to the `OUTDIR` used for
`genome_qc_pipeline.sh`, then run:

```bash
bash extract_rrna.sh --config config.sh
```

Paths can also be supplied on the command line:

```bash
bash extract_rrna.sh \
  --config config.sh \
  --qc-dir /path/to/genome_qc_output \
  --output /path/to/rrna_extracted
```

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
| `results/rna/rrna_hits.tsv` | The Bakta/Barrnap coordinates and flags written by the QC workflow |

Individual paths can be supplied through `GENOME_MANIFEST`, `DOMAIN_MAP`,
`RNA_SUMMARY` and `RRNA_HITS` in the configuration.

## Configure lengths and gaps

All length and gap boundaries are inclusive.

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

Two genes separated by exactly 5,000 bp pass the default gap rule. A gap of
5,001 bp fails. The minimum applies to both adjacent gaps, as does the maximum.

## Sequence and operon selection

Calls from [Bakta](https://github.com/oschwengers/bakta) and [Barrnap](https://github.com/tseemann/barrnap) 
are grouped by genome, contig, strand and rRNA type. Overlapping calls are 
deduplicated at ≥80% overlap of the shorter prediction using the existing 
complete-link rule. An unflagged prediction is preferred, followed by a 
longer prediction.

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
the two intergenic regions. The coordinate rules use linear contigs, with
operons spanning a circular origin outside the search.

## Outputs

| File | Content |
| --- | --- |
| `rrna_genes.tsv` | Qualifying gene copies, coordinates, lengths, predictor provenance and flags |
| `rrna_operons.tsv` | Operon coordinates, component gene IDs and both intergenic gaps |
| `rrna_summary.tsv` | Per-genome gene counts, presence flags and intact-operon counts |
| `rRNA_5S.fna`, `rRNA_16S.fna`, `rRNA_23S.fna` | Extracted qualifying gene sequences |
| `rRNA_operons.fna` | Extracted operon spans |
| `run_summary.json` | Applied parameters, inputs and aggregate counts |

FASTA identifiers encode the genome, feature type, contig, coordinates and
strand. They match `locus_id` or `operon_id` in the corresponding table.
An input genome without qualifying genes still receives a zero-count summary
row.

Set `WRITE_FASTA=0` in the `config.sh file` to produce the tables without opening genome FASTAs.
This also permits coordinate-based analyses when the original genome paths
are unavailable.

The workflow checks genome IDs, domains, annotation counts, coordinates and
sequence lengths. Outputs are prepared in a temporary directory and then
published together. A failed extraction retains the previous completed
outputs. A file lock prevents concurrent writes to the same output directory.
Repeating a run replaces its managed output files, including removal of
previous FASTAs when switching to tables-only mode.
