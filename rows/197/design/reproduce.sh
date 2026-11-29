#!/usr/bin/env bash
# Standard-library reproduction of both implementations, their hash agreement
# and every negative control under normal and optimized Python.
set -euo pipefail
cd "$(dirname "$0")"
CONTROLS="six-extras-root fano-lines m-3-mod-4 f-one perturbed-singer"
sha256sum -c source/SHA256SUMS
python3 -m unittest discover -s . -p 'test_*.py'
python3 -O -m unittest discover -s . -p 'test_*.py'
out=$(python3 check.py 2>/dev/null)
printf '%s\n' "$out"
printf '%s\n' "$out" | cmp -s - output.txt || {
    echo "ERROR: check.py output differs from output.txt" >&2; exit 1; }
python3 independent/independent_check.py 2>/dev/null | cmp -s - independent/output.txt || {
    echo "ERROR: independent output differs from independent/output.txt" >&2; exit 1; }
pinned=$(sed -n 's/^    "\([0-9a-f]\{64\}\)")$/\1/p' check.py)
for file in output.txt independent/output.txt; do
    grep -q "^summary_sha256 = $pinned$" "$file" || {
        echo "ERROR: $file does not carry the pinned summary hash" >&2; exit 1; }
done
# Each control's stdout must equal its committed record in logs/controls/
# byte for byte, in both modes, so a control cannot pass by an unrelated or
# internal failure.  Raw stdout goes to a file, so no newline is stripped.
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
for script in check.py independent/independent_check.py; do
    name=$(basename "$script" .py)
    for control in $CONTROLS; do
        for flag in "" -O; do
            status=0
            python3 $flag "$script" --negative-control "$control" > "$tmp" 2>/dev/null || status=$?
            if [ "$status" -ne 1 ] || ! grep -q '^RESULT: fails$' "$tmp" \
                    || grep -qi 'internal error' "$tmp"; then
                echo "ERROR: $script control $control ${flag:-(normal)} exited $status without a clean RESULT: fails" >&2
                exit 1
            fi
            cmp -s "$tmp" "logs/controls/$name-$control.txt" || {
                echo "ERROR: $script control $control ${flag:-(normal)} differs from logs/controls/$name-$control.txt" >&2
                exit 1; }
        done
    done
done
echo 'RESULT: family 197 design checks, hash agreement and rejection controls reproduced'
