#!/usr/bin/env bash
# Shared helpers for dataset download scripts. Source this file; do not execute it.

# Root directory for all downloaded data. Never inside this repository.
: "${PROSTATE_CURATE_DATA:=$HOME/prostate_curate_data}"

log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" >&2; }

# remote_size URL -> prints Content-Length (empty if unknown)
remote_size() {
  curl -sIL --retry 5 "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{n=$2} END{print n}'
}

local_size() {
  if [ -f "$1" ]; then wc -c < "$1" | tr -d ' '; else echo 0; fi
}

# fetch URL DEST
# Resumable, idempotent download. Skips files whose size already matches the
# server's Content-Length; resumes partial files.
fetch() {
  local url="$1" dest="$2" want have
  mkdir -p "$(dirname "$dest")"
  want="$(remote_size "$url")"
  have="$(local_size "$dest")"
  if [ -n "$want" ] && [ "$have" = "$want" ]; then
    log "ok (already complete): $(basename "$dest")"
    return 0
  fi
  log "downloading $(basename "$dest") (${want:-unknown} bytes, have $have)"
  local attempt rc=0
  for attempt in 1 2 3 4 5 6 7 8 9 10; do
    rc=0
    curl -fL --progress-bar -C - -o "$dest" "$url" || rc=$?
    [ "$rc" = 0 ] && break
    # 22 = HTTP error (e.g. 404): retrying will not help
    if [ "$rc" = 22 ]; then log "ERROR: HTTP error fetching $url"; return 1; fi
    log "curl exited $rc (attempt $attempt/10); resuming in 15s"
    sleep 15
  done
  [ "$rc" = 0 ] || { log "ERROR: giving up on $url"; return 1; }
  have="$(local_size "$dest")"
  if [ -n "$want" ] && [ "$have" != "$want" ]; then
    log "ERROR: size mismatch for $dest (got $have, expected $want)"
    return 1
  fi
}

# fetch_once URL DEST
# For dynamically generated URLs with no Content-Length and no range support.
# Downloads to a temp file and moves into place; skips if DEST already exists.
fetch_once() {
  local url="$1" dest="$2"
  mkdir -p "$(dirname "$dest")"
  if [ -s "$dest" ]; then
    log "ok (already present): $(basename "$dest")"
    return 0
  fi
  log "downloading $(basename "$dest")"
  curl -fL --progress-bar --retry 5 --retry-delay 15 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# write_manifest DIR -> DIR/MANIFEST.tsv with file, bytes, sha256 for every file
write_manifest() {
  local dir="$1" f
  (
    cd "$dir" || exit 1
    printf 'file\tbytes\tsha256\n' > MANIFEST.tsv.tmp
    find . -type f ! -name 'MANIFEST.tsv*' ! -name '*.part' | sed 's|^\./||' | sort | while read -r f; do
      printf '%s\t%s\t%s\n' "$f" "$(local_size "$f")" "$(shasum -a 256 "$f" | awk '{print $1}')"
    done >> MANIFEST.tsv.tmp
    mv MANIFEST.tsv.tmp MANIFEST.tsv
  )
  log "wrote $dir/MANIFEST.tsv"
}
