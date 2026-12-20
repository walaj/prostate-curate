#!/usr/bin/env bash
# TCGA-PRAD whole-slide H&E images (.svs) from the NCI Genomic Data Commons.
# Open access: no token needed.
#
#   diagnostic  FFPE H&E   449 slides / 403 patients / ~438 GB   (default)
#   tissue      frozen H&E 723 slides / 490 patients / ~151 GB   (--frozen)
#
# Usage:
#   datasets/tcga_prad_slides/download.sh                    # diagnostic slides
#   datasets/tcga_prad_slides/download.sh --frozen           # frozen-section slides
#   datasets/tcga_prad_slides/download.sh --list             # manifest only, no download
#   datasets/tcga_prad_slides/download.sh --jobs 6           # parallel downloads (default 4)
#   datasets/tcga_prad_slides/download.sh --cases ids.txt    # only these patients (TCGA-XX-XXXX per line)
#
# Output: $PROSTATE_CURATE_DATA/tcga_prad_slides/{diagnostic,tissue}/
# These are large; point PROSTATE_CURATE_DATA at a big volume, e.g.
#   PROSTATE_CURATE_DATA=/Volumes/wala24T/prostate_curate_data datasets/tcga_prad_slides/download.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../scripts/lib/common.sh
source "$HERE/../../scripts/lib/common.sh"

STRATEGY="Diagnostic Slide"; SUB=diagnostic; LIST=0; JOBS=4; CASES=""
while [ $# -gt 0 ]; do
  case "$1" in
    --frozen) STRATEGY="Tissue Slide"; SUB=tissue ;;
    --list) LIST=1 ;;
    --jobs) JOBS="$2"; shift ;;
    --cases) CASES="$2"; shift ;;
    -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
  shift
done

OUT="$PROSTATE_CURATE_DATA/tcga_prad_slides/$SUB"
mkdir -p "$OUT"
MANIFEST="$OUT/gdc_manifest.tsv"

log "querying GDC for TCGA-PRAD '$STRATEGY' files"
curl -fsS --retry 5 'https://api.gdc.cancer.gov/files' -H 'Content-Type: application/json' -d '{
  "filters": {"op": "and", "content": [
    {"op": "=", "content": {"field": "cases.project.project_id", "value": "TCGA-PRAD"}},
    {"op": "=", "content": {"field": "data_type", "value": "Slide Image"}},
    {"op": "=", "content": {"field": "experimental_strategy", "value": "'"$STRATEGY"'"}}]},
  "fields": "file_id,file_name,md5sum,file_size,cases.submitter_id",
  "format": "TSV", "size": 5000}' > "$MANIFEST.raw"

# normalise column order: file_id, file_name, md5, size, case
awk -F'\t' 'NR==1 { for (i = 1; i <= NF; i++) { gsub(/\r/, "", $i); c[$i] = i }; next }
  { gsub(/\r/, ""); print $c["file_id"] "\t" $c["file_name"] "\t" $c["md5sum"] "\t" $c["file_size"] "\t" $c["cases.0.submitter_id"] }' \
  "$MANIFEST.raw" | sort -k2,2 > "$MANIFEST.all"
rm -f "$MANIFEST.raw"

if [ -n "$CASES" ]; then
  awk -F'\t' 'NR==FNR { gsub(/[ \r]/, ""); if ($0 != "") want[$0] = 1; next } ($5 in want)' "$CASES" "$MANIFEST.all" > "$MANIFEST.sel"
  mv "$MANIFEST.sel" "$MANIFEST.all"
fi
{ printf 'file_id\tfile_name\tmd5\tbytes\tcase\n'; cat "$MANIFEST.all"; } > "$MANIFEST"
n="$(wc -l < "$MANIFEST.all" | tr -d ' ')"
gb="$(awk -F'\t' '{s += $4} END {printf "%.1f", s / 1e9}' "$MANIFEST.all")"
[ "$n" -gt 0 ] || { echo "no files matched" >&2; exit 1; }
log "$n slides, $gb GB -> $OUT"

if [ "$LIST" = 1 ]; then rm -f "$MANIFEST.all"; cat "$MANIFEST"; exit 0; fi

rc=0
awk -F'\t' -v d="$OUT" '{ printf "%s\t%s\t%s\t%s\t%s\n", $1, $2, $3, $4, d }' "$MANIFEST.all" |
  tr '\t' '\n' | xargs -n 5 -P "$JOBS" "$HERE/../../scripts/lib/gdc_fetch_one.sh" || rc=$?
rm -f "$MANIFEST.all"

done_n="$(find "$OUT/.verified" -name '*.ok' | wc -l | tr -d ' ')"
log "verified $done_n slides present in $OUT (this run requested $n)"
[ "$rc" = 0 ] || { log "some downloads failed; re-run to resume"; exit 1; }
log "done"
