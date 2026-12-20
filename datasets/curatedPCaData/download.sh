#!/usr/bin/env bash
# curatedPCaData (Laajala et al., Sci Data 2023; Bioconductor ExperimentHub).
# 19 harmonized prostate cancer cohorts: expression, clinical, plus copy number,
# mutations and derived scores where available. 184 .Rds files, ~343 MB total.
#
# Resources are resolved from the live ExperimentHub index, then fetched
# directly, so no R/Bioconductor installation is needed to download.
#
# Usage:
#   datasets/curatedPCaData/download.sh              # everything (~343 MB)
#   datasets/curatedPCaData/download.sh --list       # show files + sizes, download nothing
#   datasets/curatedPCaData/download.sh tcga taylor  # only the named cohorts
#
# Output: $PROSTATE_CURATE_DATA/curatedPCaData/  (default ~/prostate_curate_data)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../scripts/lib/common.sh
source "$HERE/../../scripts/lib/common.sh"

LIST=0
COHORTS=""
for arg in "$@"; do
  case "$arg" in
    --list) LIST=1 ;;
    -h|--help) sed -n '2,15p' "$0"; exit 0 ;;
    -*) echo "unknown argument: $arg" >&2; exit 2 ;;
    *) COHORTS="$COHORTS $arg" ;;
  esac
done

command -v sqlite3 >/dev/null || { echo "sqlite3 is required" >&2; exit 1; }

OUT="$PROSTATE_CURATE_DATA/curatedPCaData"
HUB_DB_URL="https://experimenthub.bioconductor.org/metadata/experimenthub.sqlite3"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

log "fetching ExperimentHub index"
curl -fsSL --retry 5 -o "$WORK/hub.sqlite3" "$HUB_DB_URL"

# ExperimentHub ID, file name, full URL for every curatedPCaData resource
sqlite3 -separator $'\t' "$WORK/hub.sqlite3" "
  SELECT r.ah_id,
         replace(p.rdatapath, 'curatedPCaData/', ''),
         l.location_prefix || p.rdatapath
  FROM resources r
  JOIN rdatapaths p        ON p.resource_id = r.id
  JOIN location_prefixes l ON l.id = r.location_prefix_id
  WHERE p.rdatapath LIKE 'curatedPCaData/%'
    AND r.rdatadateremoved IS NULL
  ORDER BY p.rdatapath;" > "$WORK/index.tsv"

if [ -n "$COHORTS" ]; then
  : > "$WORK/selected.tsv"
  for c in $COHORTS; do
    awk -F'\t' -v c="$c" 'index($2, c "_") == 1' "$WORK/index.tsv" >> "$WORK/selected.tsv"
    grep -q "	${c}_" "$WORK/selected.tsv" || { echo "no resources for cohort: $c" >&2; exit 1; }
  done
  mv "$WORK/selected.tsv" "$WORK/index.tsv"
fi

n="$(wc -l < "$WORK/index.tsv" | tr -d ' ')"
[ "$n" -gt 0 ] || { echo "no curatedPCaData resources found in the hub index" >&2; exit 1; }

if [ "$LIST" = 1 ]; then
  total=0
  while IFS=$'\t' read -r id name url <&3; do
    size="$(remote_size "$url")"
    printf '%s\t%s\t%s\n' "$id" "$name" "${size:-NA}"
    total=$((total + ${size:-0}))
  done 3< "$WORK/index.tsv"
  log "$n files, $((total / 1000000)) MB"
  exit 0
fi

log "$n files to fetch into $OUT"
while IFS=$'\t' read -r id name url <&3; do
  fetch "$url" "$OUT/rds/$name"
done 3< "$WORK/index.tsv"

mkdir -p "$OUT"
{ printf 'experimenthub_id\tfile\turl\n'; cat "$WORK/index.tsv"; } > "$OUT/experimenthub_index.tsv"

write_manifest "$OUT"
log "done: $OUT"
