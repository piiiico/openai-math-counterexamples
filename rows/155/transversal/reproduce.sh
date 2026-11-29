#!/usr/bin/env bash
# Standard-library reproduction of both implementations, their hash agreement
# and every negative control under normal and optimized Python.
# Each full run takes about 30 s; the 20 control runs are run in parallel.
set -euo pipefail
cd "$(dirname "$0")"
CONTROLS="moved-lift wrong-residue lean-alphabet m2 union-27"
JOBS=${JOBS:-4}
sha256sum -c source/SHA256SUMS
python3 -m unittest discover -s . -p 'test_*.py'
python3 -O -m unittest discover -s . -p 'test_*.py'
python3 -m unittest discover -s m3 -p 'test_*.py'
python3 -O -m unittest discover -s m3 -p 'test_*.py'
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 check.py > "$tmp/check.out" 2>/dev/null
cat "$tmp/check.out"
cmp -s "$tmp/check.out" output.txt || {
    echo "ERROR: check.py output differs from output.txt" >&2; exit 1; }
python3 independent/independent_check.py > "$tmp/independent.out" 2>/dev/null
cmp -s "$tmp/independent.out" independent/output.txt || {
    echo "ERROR: independent output differs from independent/output.txt" >&2; exit 1; }
pinned=$(sed -n 's/^    "\([0-9a-f]\{64\}\)")$/\1/p' check.py)
for file in output.txt independent/output.txt; do
    grep -q "^summary_sha256 = $pinned$" "$file" || {
        echo "ERROR: $file does not carry the pinned summary hash" >&2; exit 1; }
done
# Each control's stdout must equal its committed record in logs/controls/
# byte for byte, in both modes, so a control cannot pass by an unrelated or
# internal failure.  Raw stdout goes to a file, so no newline is stripped.
run_one() {
    script=$1; control=$2; flag=$3; tmp=$4
    name=$(basename "$script" .py)
    tag="$name-$control${flag:+-O}"
    status=0
    python3 $flag "$script" --negative-control "$control" > "$tmp/$tag.txt" 2> "$tmp/$tag.err" || status=$?
    if [ "$status" -ne 1 ] || ! grep -q '^RESULT: fails$' "$tmp/$tag.txt" \
            || grep -qi 'internal error\|traceback' "$tmp/$tag.txt" "$tmp/$tag.err"; then
        echo "ERROR: $script control $control ${flag:-(normal)} exited $status without a clean RESULT: fails" >&2
        return 1
    fi
    cmp -s "$tmp/$tag.txt" "logs/controls/$name-$control.txt" || {
        echo "ERROR: $script control $control ${flag:-(normal)} differs from logs/controls/$name-$control.txt" >&2
        return 1; }
}
export -f run_one
for script in check.py independent/independent_check.py; do
    for control in $CONTROLS; do
        for flag in "" -O; do
            printf '%s %s %s\n' "$script" "$control" "${flag:-none}"
        done
    done
done | xargs -P "$JOBS" -n 3 bash -c 'f=$4; [ "$f" = none ] && f=""; run_one "$2" "$3" "$f" "$1"' _ "$tmp"
echo 'RESULT: family 155 transversal checks, hash agreement and rejection controls reproduced'
