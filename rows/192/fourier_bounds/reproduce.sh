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
    python3 $flag check.py > "$tmp/report"
    cmp "$tmp/report" output.txt
    python3 $flag -m unittest -q test_check
    for mutation in negative-weight omit-energy flip-triangle flip-output low-degree-dual; do
        status=0
        python3 $flag check.py --negative-control "$mutation" > "$tmp/out" 2> "$tmp/err" || status=$?
        if [ "$status" -ne 1 ] || [ -s "$tmp/out" ] || ! grep -q '^RESULT: rejected' "$tmp/err"; then
            cat "$tmp/out" "$tmp/err" >&2
            echo "unexpected result for $mutation" >&2
            exit 1
        fi
    done
done
cat "$tmp/report"
echo "Both modes passed, including all negative controls."
sh sixteen/reproduce.sh
sh eighteen/reproduce.sh
sh observations/reproduce.sh
