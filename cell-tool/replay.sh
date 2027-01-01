#!/bin/sh
# Fresh dynamic replay, no simulator and no solver.
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
case "${1:-check}" in
    check|alternate) mode=${1:-check} ;;
    *) echo 'use sh replay.sh [check|alternate]' >&2; exit 2 ;;
esac
shasum -a 256 -c SHA256SUMS > /dev/null
python3 -B constants.py
sh build.sh "$mode"
log="build/live-$mode.log"
nice -n 15 python3 -B batch.py "$mode" > "$log" || { cat "$log"; exit 1; }
python3 -B audit.py "$log"
