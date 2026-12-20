#!/usr/bin/env bash
# Grist et al., Cell 2025 (PMID 40865526) -- STAMPEDE abiraterone/docetaxel
# tumor transcriptomes. GEO: GSE224644, platform GPL5175 (Affymetrix HuEx 1.0 ST).
#
# Usage:
#   datasets/grist_2025_cell/download.sh            # processed data + metadata
#   datasets/grist_2025_cell/download.sh --raw      # also the 31 GB CEL archive
#
# Output: $PROSTATE_CURATE_DATA/grist_2025_cell/  (default ~/prostate_curate_data)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=../../scripts/lib/common.sh
source "$HERE/../../scripts/lib/common.sh"

RAW=0
for arg in "$@"; do
  case "$arg" in
    --raw) RAW=1 ;;
    -h|--help) sed -n '2,10p' "$0"; exit 0 ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done

GSE=GSE224644
GEO="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/$GSE"
OUT="$PROSTATE_CURATE_DATA/grist_2025_cell"

# Normalized expression matrix + per-sample characteristics (189 MB)
fetch "$GEO/matrix/${GSE}_series_matrix.txt.gz" "$OUT/geo/${GSE}_series_matrix.txt.gz"

# Platform table: transcript cluster ID (matrix row IDs) -> gene assignment.
# GEO has no curated .annot file for GPL5175, so pull the full platform record.
fetch_once "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL5175&targ=self&form=text&view=data" \
           "$OUT/geo/GPL5175_platform_table.txt"

if [ "$RAW" = 1 ]; then
  # Raw CEL files, one per sample (31 GB tar; left unextracted)
  fetch "$GEO/suppl/${GSE}_RAW.tar" "$OUT/geo/${GSE}_RAW.tar"
fi

write_manifest "$OUT"
log "done: $OUT"
