#!/usr/bin/env bash
# Paths are relative to this configuration file unless they are absolute.
CONFIG_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
QC_DIR="${QC_DIR:-}"
OUTDIR="${OUTDIR:-$CONFIG_DIR/rrna_extracted}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

# Inclusive minimum gene lengths, in bp.
RRNA_5S_MIN_BP="${RRNA_5S_MIN_BP:-80}"
RRNA_16S_MIN_BP_BACTERIA="${RRNA_16S_MIN_BP_BACTERIA:-1200}"
RRNA_16S_MIN_BP_ARCHAEA="${RRNA_16S_MIN_BP_ARCHAEA:-900}"
RRNA_23S_MIN_BP="${RRNA_23S_MIN_BP:-1900}"
# Unknown-domain 16S calls use the bacterial cutoff unless set explicitly.
RRNA_16S_MIN_BP_UNKNOWN="${RRNA_16S_MIN_BP_UNKNOWN:-$RRNA_16S_MIN_BP_BACTERIA}"

# Inclusive gap limits for both 16S-to-23S and 23S-to-5S.
OPERON_MIN_GAP_BP="${OPERON_MIN_GAP_BP:-0}"
OPERON_MAX_GAP_BP="${OPERON_MAX_GAP_BP:-5000}"

# Write gene and operon FASTAs. Set 0 for coordinates and summaries only.
WRITE_FASTA="${WRITE_FASTA:-1}"

# Optional input-file overrides. Defaults come from the QC_DIR above.
GENOME_MANIFEST="${GENOME_MANIFEST:-}"
DOMAIN_MAP="${DOMAIN_MAP:-}"
RNA_SUMMARY="${RNA_SUMMARY:-}"
RRNA_HITS="${RRNA_HITS:-}"
