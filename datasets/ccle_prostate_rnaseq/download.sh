#!/usr/bin/env bash
# CCLE prostate cell line RNA-seq (Ghandi et al., Nature 2019; PRJNA523380).
# Open access. Paired-end 101 bp, one run per line, 78.6 GB of FASTQ in total.
# Intended as a positive/negative control set for fusion calling.
#
# Usage:
#   datasets/ccle_prostate_rnaseq/download.sh            # all eight lines
#   datasets/ccle_prostate_rnaseq/download.sh --list     # manifest only
#   datasets/ccle_prostate_rnaseq/download.sh VCAP NCIH660   # selected lines
#   datasets/ccle_prostate_rnaseq/download.sh --source sra   # via NCBI/AWS + fasterq-dump
#
# --source ena (default) downloads ready-made fastq.gz from the European archive.
# --source sra downloads .sra files from AWS and converts them; use it when ENA
# is slow. It needs sra-tools and pigz (see scripts/sra_fastq.sh).
#
# Output: $PROSTATE_CURATE_DATA/ccle_prostate_rnaseq/
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/../../scripts/lib/common.sh"

# line:run
RUNS="VCAP:SRR8618305 NCIH660:SRR8616157 LNCAP:SRR8615547 22RV1:SRR8616169
      PC3:SRR8615641 DU145:SRR8615300 MDAPCA2B:SRR8615579 PRECLH:SRR8615973"

FLAGS=""; WANT=""; SOURCE=ena; prev=""
for arg in "$@"; do
  if [ "$prev" = --source ]; then SOURCE="$arg"; prev=""; continue; fi
  case "$arg" in
    --source) prev=--source ;;
    --list) FLAGS="--list" ;;
    -h|--help) sed -n '2,16p' "$0"; exit 0 ;;
    -*) echo "unknown argument: $arg" >&2; exit 2 ;;
    *) WANT="$WANT $arg" ;;
  esac
done

ACC=""
for pair in $RUNS; do
  line="${pair%%:*}"; run="${pair##*:}"
  if [ -z "$WANT" ]; then ACC="$ACC $run"; else
    for w in $WANT; do [ "$w" = "$line" ] && ACC="$ACC $run"; done
  fi
done
[ -n "$ACC" ] || { echo "no matching cell lines; choose from: $(echo $RUNS | sed 's/:[A-Z0-9]*//g')" >&2; exit 1; }

# shellcheck disable=SC2086
case "$SOURCE" in ena|sra) ;; *) echo "--source must be ena or sra" >&2; exit 2 ;; esac
exec "$HERE/../../scripts/${SOURCE}_fastq.sh" $FLAGS --jobs 4 "$PROSTATE_CURATE_DATA/ccle_prostate_rnaseq" $ACC
