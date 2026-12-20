#!/usr/bin/env bash
# Download FASTQ files for open-access sequencing runs from the European
# Nucleotide Archive (mirrors SRA), with md5 verification and resume.
#
# Usage:
#   scripts/ena_fastq.sh [--list] [--jobs N] OUT_DIR ACCESSION [ACCESSION ...]
#
# ACCESSION is a run (SRR/ERR/DRR) or a whole study (PRJNA/PRJEB/SRP...).
# Writes OUT_DIR/<run>_1.fastq.gz etc. and OUT_DIR/ena_manifest.tsv.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/lib/common.sh"

LIST=0; JOBS=4
while [ $# -gt 0 ]; do
  case "$1" in
    --list) LIST=1; shift ;;
    --jobs) JOBS="$2"; shift 2 ;;
    -h|--help) sed -n '2,10p' "$0"; exit 0 ;;
    *) break ;;
  esac
done
[ $# -ge 2 ] || { sed -n '2,10p' "$0" >&2; exit 2; }
OUT="$1"; shift
mkdir -p "$OUT"
TMP="$(mktemp)"; trap 'rm -f "$TMP" "$TMP.files"' EXIT

FIELDS="run_accession,sample_alias,library_layout,read_count,fastq_ftp,fastq_md5,fastq_bytes"
for acc in "$@"; do
  curl -fsS --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$acc&result=read_run&fields=$FIELDS&format=tsv" |
    awk 'NR > 1' >> "$TMP"
done
[ -s "$TMP" ] || { echo "no runs found for: $*" >&2; exit 1; }
{ printf 'run\tsample\tlayout\tread_count\tfastq_ftp\tfastq_md5\tfastq_bytes\n'; sort -u "$TMP"; } > "$OUT/ena_manifest.tsv"

# one line per file: url, name, md5, bytes
awk -F'\t' 'NR > 1 { n = split($5, u, ";"); split($6, m, ";"); split($7, b, ";")
  for (i = 1; i <= n; i++) { k = split(u[i], parts, "/"); print "https://" u[i] "\t" parts[k] "\t" m[i] "\t" b[i] } }' \
  "$OUT/ena_manifest.tsv" > "$TMP.files"
n="$(wc -l < "$TMP.files" | tr -d ' ')"
gb="$(awk -F'\t' '{s += $4} END {printf "%.1f", s / 1e9}' "$TMP.files")"
[ "$n" -gt 0 ] || { echo "runs found but no FASTQ files are published for them" >&2; exit 1; }
log "$n FASTQ files, $gb GB -> $OUT"
if [ "$LIST" = 1 ]; then cat "$OUT/ena_manifest.tsv"; exit 0; fi

rc=0
awk -F'\t' -v d="$OUT" '{ printf "%s\n%s\n%s\n%s\n%s\n", $1, $2, $3, $4, d }' "$TMP.files" |
  xargs -n 5 -P "$JOBS" "$HERE/lib/fetch_verify.sh" || rc=$?
done_n="$(find "$OUT/.verified" -name '*.ok' | wc -l | tr -d ' ')"
log "verified $done_n files present in $OUT (this run requested $n)"
[ "$rc" = 0 ] || { log "some downloads failed; re-run to resume"; exit 1; }
log "done"
