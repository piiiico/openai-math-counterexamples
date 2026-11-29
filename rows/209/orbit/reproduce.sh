#!/usr/bin/env bash
# Reproduce both implementations, their hash agreement, the unit tests, the
# source pins and every negative control under normal and optimized Python.
# check.py needs only the standard library; the independent implementation
# runs under uv with galois 0.4.6 and numpy 2.2.6.
set -euo pipefail
cd "$(dirname "$0")"
CONTROLS="weight-a branch-point p-over-k0 twist-2s4 q-in-5E"
UV_RUN=(uv run --no-project --with galois==0.4.6 --with numpy==2.2.6 python)
sha256sum -c source/SHA256SUMS
python3 -m unittest discover -s . -p 'test_*.py'
python3 -O -m unittest discover -s . -p 'test_*.py'
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 check.py --summary-json "$tmp/check.json" > "$tmp/check.out"
cat "$tmp/check.out"
cmp -s "$tmp/check.out" output.txt || {
    echo "ERROR: check.py output differs from output.txt" >&2; exit 1; }
python3 -O check.py > "$tmp/check-O.out"
cmp -s "$tmp/check-O.out" output.txt || {
    echo "ERROR: python3 -O check.py output differs from output.txt" >&2; exit 1; }
"${UV_RUN[@]}" independent/independent_check.py --summary-json "$tmp/independent.json" \
    > "$tmp/independent.out"
cmp -s "$tmp/independent.out" independent/output.txt || {
    echo "ERROR: independent output differs from independent/output.txt" >&2; exit 1; }
cmp -s "$tmp/check.json" "$tmp/independent.json" || {
    echo "ERROR: the two canonical summaries differ" >&2; exit 1; }
pinned=$(sed -n 's/^    "\([0-9a-f]\{64\}\)")$/\1/p' check.py)
[ -n "$pinned" ] || { echo "ERROR: no pinned hash in check.py" >&2; exit 1; }
for file in output.txt independent/output.txt; do
    grep -q "^summary_sha256 = $pinned$" "$file" || {
        echo "ERROR: $file does not carry the pinned summary hash" >&2; exit 1; }
done
[ "$(sha256sum < "$tmp/check.json" | cut -d' ' -f1)" = "$pinned" ] || {
    echo "ERROR: hashed bytes do not match the pinned hash" >&2; exit 1; }
# Each control must exit 1 with a clean RESULT: fails, in both modes, and its
# stdout must equal the committed record in logs/controls/ byte for byte.
for control in $CONTROLS; do
    for flag in "" -O; do
        status=0
        python3 $flag check.py --negative-control "$control" > "$tmp/c.txt" 2> "$tmp/c.err" || status=$?
        if [ "$status" -ne 1 ] || ! grep -q '^RESULT: fails$' "$tmp/c.txt" \
                || grep -qi 'internal error\|traceback' "$tmp/c.txt" "$tmp/c.err"; then
            echo "ERROR: control $control ${flag:-(normal)} exited $status without a clean RESULT: fails" >&2
            exit 1
        fi
        cmp -s "$tmp/c.txt" "logs/controls/check-$control.txt" || {
            echo "ERROR: control $control ${flag:-(normal)} differs from logs/controls/check-$control.txt" >&2
            exit 1; }
        echo "control $control ${flag:-(normal)}: exit 1, RESULT: fails"
    done
done
echo 'RESULT: family 209 orbit checks, hash agreement and rejection controls reproduced'
