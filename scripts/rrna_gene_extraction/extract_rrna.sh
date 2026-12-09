#!/usr/bin/env bash
# Extract length-qualified rRNA genes and identify linked rRNA operons.
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${RRNA_CONFIG:-$ROOT/config.sh}"
qc_override=""
output_override=""

usage() {
    cat <<'HELP'
Extract rRNA sequences from genome_quality_classification outputs.

  bash extract_rrna.sh --qc-dir /path/to/qc_output --output /path/to/rrna
  bash extract_rrna.sh --config config.local.sh

Options
  --config FILE     Configuration file, default config.sh beside this script
  --qc-dir DIR      OUTDIR used by genome_qc_pipeline.sh
  --output DIR      Extraction output directory
  -h, --help        Show help

Gene lengths, intergenic gaps and individual input paths are set in config.sh.
Command-line paths use the launch directory. Configuration paths use the
directory containing the selected configuration file.
HELP
}

absolute_path() {
    case "$1" in
        /*) printf '%s\n' "$1" ;;
        *) printf '%s/%s\n' "$PWD" "$1" ;;
    esac
}

need_value() {
    (( $# >= 2 )) && [[ -n "$2" ]] || {
        printf 'Missing value after %s\n' "$1" >&2
        exit 2
    }
}

while (( $# > 0 )); do
    case "$1" in
        --config) need_value "$@"; CONFIG="$(absolute_path "$2")"; shift 2 ;;
        --qc-dir) need_value "$@"; qc_override="$(absolute_path "$2")"; shift 2 ;;
        --output) need_value "$@"; output_override="$(absolute_path "$2")"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) printf 'Unknown argument %s\n' "$1" >&2; usage >&2; exit 2 ;;
    esac
done

[[ -r "$CONFIG" ]] || { printf 'Cannot read configuration %s\n' "$CONFIG" >&2; exit 1; }
# shellcheck source=/dev/null
source "$CONFIG"
CONFIG_DIR="$(cd -- "$(dirname -- "$CONFIG")" && pwd)"
QC_DIR="${qc_override:-${QC_DIR:-}}"
OUTDIR="${output_override:-${OUTDIR:-$CONFIG_DIR/rrna_extracted}}"
PYTHON_BIN="${PYTHON_BIN:-python3}"
for variable in QC_DIR OUTDIR GENOME_MANIFEST DOMAIN_MAP RNA_SUMMARY RRNA_HITS; do
    value="${!variable:-}"
    if [[ -n "$value" && "$value" != /* ]]; then
        printf -v "$variable" '%s/%s' "$CONFIG_DIR" "$value"
    fi
done

# QC_DIR supplies every input path that is not set individually.
if [[ -z "$QC_DIR" ]]; then
    for variable in GENOME_MANIFEST DOMAIN_MAP RNA_SUMMARY RRNA_HITS; do
        if [[ -z "${!variable:-}" ]]; then
            printf 'Set QC_DIR in %s or pass --qc-dir\n' "$CONFIG" >&2
            exit 2
        fi
    done
fi

GENOME_MANIFEST="${GENOME_MANIFEST:-$QC_DIR/work/genomes.tsv}"
DOMAIN_MAP="${DOMAIN_MAP:-$QC_DIR/work/gtdb_domain.tsv}"
RNA_SUMMARY="${RNA_SUMMARY:-$QC_DIR/results/rna/rna_summary.tsv}"
RRNA_HITS="${RRNA_HITS:-$QC_DIR/results/rna/rrna_hits.tsv}"
exec "$PYTHON_BIN" "$ROOT/scripts/extract_rrna.py" \
    --manifest "$GENOME_MANIFEST" --domain-map "$DOMAIN_MAP" \
    --rna-summary "$RNA_SUMMARY" --hits "$RRNA_HITS" --output "$OUTDIR" \
    --min-5s "${RRNA_5S_MIN_BP:-80}" \
    --min-16s-bacteria "${RRNA_16S_MIN_BP_BACTERIA:-1200}" \
    --min-16s-archaea "${RRNA_16S_MIN_BP_ARCHAEA:-900}" \
    --min-16s-unknown "${RRNA_16S_MIN_BP_UNKNOWN:-${RRNA_16S_MIN_BP_BACTERIA:-1200}}" \
    --min-23s "${RRNA_23S_MIN_BP:-1900}" \
    --operon-min-gap "${OPERON_MIN_GAP_BP:-0}" \
    --operon-max-gap "${OPERON_MAX_GAP_BP:-5000}" \
    --write-fasta "${WRITE_FASTA:-1}"
