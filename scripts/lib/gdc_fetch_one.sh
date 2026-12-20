#!/usr/bin/env bash
# Fetch one open-access GDC file, resumable, and verify its md5.
# Usage: gdc_fetch_one.sh FILE_ID FILE_NAME MD5 SIZE DEST_DIR
set -uo pipefail
id="$1"; name="$2"; md5="$3"; size="$4"; dir="$5"
dest="$dir/$name"
ok="$dir/.verified/$name.ok"
mkdir -p "$dir/.verified"
ts() { date '+%Y-%m-%d %H:%M:%S'; }

[ -f "$ok" ] && [ -f "$dest" ] && exit 0

have=0; [ -f "$dest" ] && have="$(wc -c < "$dest" | tr -d ' ')"
if [ "$have" -gt "$size" ]; then rm -f "$dest"; have=0; fi

attempt=0
while [ "$have" -lt "$size" ] && [ "$attempt" -lt 20 ]; do
  attempt=$((attempt + 1))
  curl -fsSL -C - -o "$dest" "https://api.gdc.cancer.gov/data/$id" || sleep 20
  have=0; [ -f "$dest" ] && have="$(wc -c < "$dest" | tr -d ' ')"
done

if [ "$have" != "$size" ]; then
  echo "[$(ts)] FAIL size $name ($have of $size)"; exit 1
fi
got="$(md5 -q "$dest" 2>/dev/null || md5sum "$dest" | awk '{print $1}')"
if [ "$got" != "$md5" ]; then
  echo "[$(ts)] FAIL md5 $name (removed; will re-download on next run)"; rm -f "$dest"; exit 1
fi
: > "$ok"
echo "[$(ts)] ok $name"
