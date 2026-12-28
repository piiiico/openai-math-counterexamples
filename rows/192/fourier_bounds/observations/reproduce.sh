#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
if [ -d /dev/shm ] && [ -w /dev/shm ]; then
    export TMPDIR=/dev/shm
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for flag in "" -O; do
    python3 $flag check_observations.py > "$tmp/report"
    cmp "$tmp/report" output.txt
    python3 $flag -m unittest -q test_observations
    for bad in move-vertex low-cost small-binary high-multiplier; do
        code=0
        python3 $flag check_observations.py --negative-control "$bad" > "$tmp/out" 2> "$tmp/err" || code=$?
        if [ "$code" -ne 1 ] || [ -s "$tmp/out" ] || ! grep -q "^RESULT: rejected" "$tmp/err"; then
            cat "$tmp/out" "$tmp/err" >&2
            echo "Unexpected exit status for $bad" >&2
            exit 1
        fi
    done
done
cat "$tmp/report"
echo "Both modes passed, including all negative controls."
