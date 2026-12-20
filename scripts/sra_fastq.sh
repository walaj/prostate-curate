#!/usr/bin/env bash
# Download open-access SRA runs from the NCBI open-data bucket on AWS and
# convert them to gzipped FASTQ. Alternative to scripts/ena_fastq.sh for when
# the European archive is slow. Needs sra-tools (fasterq-dump) and pigz:
#   micromamba create -n sratools -c conda-forge -c bioconda sra-tools pigz
#   micromamba run -n sratools scripts/sra_fastq.sh OUT_DIR SRR...
#
# Usage:
#   scripts/sra_fastq.sh [--list] [--jobs N] [--threads N] [--keep-sra] OUT_DIR RUN [RUN ...]
#
# Steps per run: download .sra (+ .vdbcache) with md5 check -> fasterq-dump ->
# check read-pair count against the archive record -> pigz -> remove .sra.
# Writes OUT_DIR/<run>_1.fastq.gz, <run>_2.fastq.gz and OUT_DIR/sra_manifest.tsv.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/lib/common.sh"

LIST=0; JOBS=4; THREADS=8; KEEP=0
while [ $# -gt 0 ]; do
  case "$1" in
    --list) LIST=1; shift ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --keep-sra) KEEP=1; shift ;;
    -h|--help) sed -n '2,15p' "$0"; exit 0 ;;
    *) break ;;
  esac
done
[ $# -ge 2 ] || { sed -n '2,15p' "$0" >&2; exit 2; }
OUT="$1"; shift
mkdir -p "$OUT/sra" "$OUT/tmp" "$OUT/.verified"
MAN="$OUT/sra_manifest.tsv"

# run, kind, url, md5, bytes  (full-quality .sra and its .vdbcache, if any)
printf 'run\tkind\turl\tmd5\tbytes\n' > "$MAN"
for run in "$@"; do
  curl -fsS --retry 5 "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$run&accept-alternate-locations=yes" |
    python3 -I -c '
import sys, json
run = sys.argv[1]
seen = set()  # some runs list several .sra objects; keep the first free one of each kind
for f in json.load(sys.stdin)["result"][0].get("files", []):
    if f.get("type") not in ("sra", "vdbcache") or "sralite" in f.get("name", "") or f["type"] in seen:
        continue
    for loc in f.get("locations", []):
        if loc.get("link") and not loc.get("payRequired") and not loc.get("ceRequired"):
            print(run, f["type"], loc["link"], f["md5"], f["size"], sep="\t")
            seen.add(f["type"])
            break
' "$run" >> "$MAN"
  grep -q "^$run	sra	" "$MAN" || { echo "no free .sra location found for $run" >&2; exit 1; }
done
gb="$(awk -F'\t' 'NR > 1 {s += $5} END {printf "%.1f", s / 1e9}' "$MAN")"
log "$# runs, $gb GB of SRA files -> $OUT"
if [ "$LIST" = 1 ]; then cat "$MAN"; exit 0; fi

command -v fasterq-dump >/dev/null || { echo "fasterq-dump not found (see header for install)" >&2; exit 1; }
command -v pigz >/dev/null || { echo "pigz not found (see header for install)" >&2; exit 1; }

# 1. download, in parallel, skipping runs that are already converted
rc=0
awk -F'\t' 'NR > 1' "$MAN" | while IFS=$'\t' read -r run kind url md5 bytes; do
  [ -f "$OUT/.verified/$run.fastq.ok" ] && continue
  name="$run.sra"; [ "$kind" = vdbcache ] && name="$run.sra.vdbcache"
  printf '%s\n%s\n%s\n%s\n%s\n' "$url" "$name" "$md5" "$bytes" "$OUT/sra"
done | xargs -n 5 -P "$JOBS" "$HERE/lib/fetch_verify.sh" || rc=$?
[ "$rc" = 0 ] || { log "some downloads failed; re-run to resume"; exit 1; }

# 2. convert, one run at a time
for run in "$@"; do
  if [ -f "$OUT/.verified/$run.fastq.ok" ]; then log "ok (already converted): $run"; continue; fi
  log "converting $run to FASTQ"
  rm -rf "$OUT/tmp/$run"; mkdir -p "$OUT/tmp/$run"
  fasterq-dump --split-3 --threads "$THREADS" --temp "$OUT/tmp/$run" -O "$OUT/tmp/$run" "$OUT/sra/$run.sra" \
    > "$OUT/tmp/$run.fasterq.log" 2>&1 || { log "ERROR: fasterq-dump failed for $run (see $OUT/tmp/$run.fasterq.log)"; exit 1; }
  n1=$(( $(wc -l < "$OUT/tmp/$run/${run}_1.fastq") / 4 ))
  n2=$(( $(wc -l < "$OUT/tmp/$run/${run}_2.fastq") / 4 ))
  want="$(curl -fsS --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=read_count&format=tsv" | awk 'NR == 2 {print $2}')"
  if [ "$n1" != "$n2" ] || { [ -n "$want" ] && [ "$n1" != "$want" ]; }; then
    log "ERROR: read count mismatch for $run (R1 $n1, R2 $n2, archive ${want:-unknown})"; exit 1
  fi
  pigz -p "$THREADS" "$OUT/tmp/$run"/*.fastq
  mv "$OUT/tmp/$run"/*.fastq.gz "$OUT/"
  rm -rf "$OUT/tmp/$run"
  echo "$n1" > "$OUT/.verified/$run.fastq.ok"
  [ "$KEEP" = 1 ] || rm -f "$OUT/sra/$run.sra" "$OUT/sra/$run.sra.vdbcache"
  log "ok $run: $n1 read pairs"
done
log "done"
