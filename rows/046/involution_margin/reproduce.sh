#!/usr/bin/env bash
# Standard-library reproduction of both implementations, their hash agreement
# and every negative control under normal and optimized Python.
set -euo pipefail
cd "$(dirname "$0")"
CONTROLS="even-shift odd-complement d-no-shift t-quarter t-6-25 drop-block"
(cd source && sha256sum -c SHA256SUMS)
python3 -m unittest discover -s . -p 'test_*.py'
python3 -O -m unittest discover -s . -p 'test_*.py'
(cd independent && python3 -m unittest discover -s . -p 'test_*.py' \
    && python3 -O -m unittest discover -s . -p 'test_*.py')
out=$(python3 check.py 2>/dev/null)
printf '%s\n' "$out"
printf '%s\n' "$out" | cmp -s - output.txt || {
    echo "ERROR: check.py output differs from output.txt" >&2; exit 1; }
python3 independent/independent_check.py 2>/dev/null | cmp -s - independent/output.txt || {
    echo "ERROR: independent output differs from independent/output.txt" >&2; exit 1; }
pinned=$(sed -n 's/^    "\([0-9a-f]\{64\}\)")$/\1/p' check.py)
[ "${#pinned}" -eq 64 ] || { echo "ERROR: no pinned hash in check.py" >&2; exit 1; }
for file in output.txt independent/output.txt; do
    grep -q "^summary_sha256 = $pinned$" "$file" || {
        echo "ERROR: $file does not carry the pinned summary hash" >&2; exit 1; }
    tail -n 1 "$file" | grep -q '^RESULT: holds$' || {
        echo "ERROR: $file does not end with RESULT: holds" >&2; exit 1; }
done
# Each control must exit 1, write nothing to stderr, end with RESULT: fails
# and print stdout equal to its committed record in logs/controls/ byte for
# byte, in both modes.  Raw stdout goes to a file, so no newline is stripped.
tmp=$(mktemp)
err=$(mktemp)
trap 'rm -f "$tmp" "$err"' EXIT
for script in check.py independent/independent_check.py; do
    name=$(basename "$script" .py)
    for control in $CONTROLS; do
        for flag in "" -O; do
            status=0
            python3 $flag "$script" --negative-control "$control" > "$tmp" 2> "$err" || status=$?
            if [ "$status" -ne 1 ] || ! tail -n 1 "$tmp" | grep -q '^RESULT: fails$' \
                    || [ -s "$err" ]; then
                echo "ERROR: $script control $control ${flag:-(normal)} exited $status, wrote to stderr, or did not end with RESULT: fails" >&2
                exit 1
            fi
            cmp -s "$tmp" "logs/controls/$name-$control.txt" || {
                echo "ERROR: $script control $control ${flag:-(normal)} differs from logs/controls/$name-$control.txt" >&2
                exit 1; }
        done
    done
done
find . -name __pycache__ -type d -prune -exec rm -rf {} +
echo 'RESULT: family 046 involution algebra, margin, hash agreement and rejection controls reproduced'
