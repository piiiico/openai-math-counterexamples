#!/usr/bin/env bash
# Reproduce both implementations, their hash agreement, the unit tests and
# every negative control under normal and optimized Python.
# Needs uv and Python 3.13; dependencies are pinned in requirements.txt
# (sympy 1.14.0, mpmath 1.3.0).  About a minute with JOBS=6.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-3.13}
RUN="uv run --no-project --python $PY --with-requirements $PWD/requirements.txt python"
CONTROLS="zeta6-action blowup-c-shifts drop-P1xP1 sum-primes mod2-grading delta-127"
JOBS=${JOBS:-4}
sha256sum -c source/SHA256SUMS
for file in introduction.tex morse.tex geometry.tex dynamics.tex counts.tex handles.tex; do
    cmp -s "source/$file" "independent/$file" || {
        echo "ERROR: independent/$file differs from source/$file" >&2; exit 1; }
done
$RUN -m unittest -q test_check
$RUN -O -m unittest -q test_check
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
$RUN check.py > "$tmp/check.out" 2>/dev/null
cat "$tmp/check.out"
cmp -s "$tmp/check.out" output.txt || {
    echo "ERROR: check.py output differs from output.txt" >&2; exit 1; }
$RUN -O check.py > "$tmp/check-O.out" 2>/dev/null
cmp -s "$tmp/check-O.out" output.txt || {
    echo "ERROR: check.py -O output differs from output.txt" >&2; exit 1; }
for flag in "" -O; do
    (cd independent && $RUN $flag independent_check.py) > "$tmp/independent.out" 2>/dev/null
    cmp -s "$tmp/independent.out" independent/output.txt || {
        echo "ERROR: independent output ${flag:-(normal)} differs from independent/output.txt" >&2; exit 1; }
done
pinned=$(sed -n 's/^    "\([0-9a-f]\{64\}\)")$/\1/p' check.py)
[ -n "$pinned" ] || { echo "ERROR: no pinned hash in check.py" >&2; exit 1; }
for file in output.txt independent/output.txt; do
    grep -q "^summary_sha256 = $pinned$" "$file" || {
        echo "ERROR: $file does not carry the pinned summary hash" >&2; exit 1; }
done
# the two canonical blocks (summary line included) must be byte-identical
cmp -s <(sed -n '1,/^summary_sha256 = /p' output.txt) \
       <(sed -n '1,/^summary_sha256 = /p' independent/output.txt) || {
    echo "ERROR: the canonical blocks differ" >&2; exit 1; }
# Each control must exit 1 with a clean RESULT: fails, reject its intended
# item, and its stdout must equal the committed record in logs/controls/
# byte for byte, in both modes.
run_one() {
    script=$1; control=$2; flag=$3; tmp=$4; run=$5
    name=$(basename "$script" .py)
    tag="$name-$control${flag:+-O}"
    status=0
    (cd "$(dirname "$script")" && $run $flag "$(basename "$script")" --negative-control "$control") \
        > "$tmp/$tag.txt" 2> "$tmp/$tag.err" || status=$?
    if [ "$status" -ne 1 ] || ! grep -q '^RESULT: fails$' "$tmp/$tag.txt" \
            || grep -qi 'traceback' "$tmp/$tag.txt" "$tmp/$tag.err"; then
        echo "ERROR: $script control $control ${flag:-(normal)} exited $status without a clean RESULT: fails" >&2
        return 1
    fi
    target=$($run -c 'import sys, check; print(check.CONTROL_TARGETS[sys.argv[1]])' "$control")
    grep -q "^$target fails$" "$tmp/$tag.txt" && \
        grep -q "^# intended rejection: $target fails$" "$tmp/$tag.txt" || {
        echo "ERROR: $script control $control ${flag:-(normal)} did not reject $target" >&2
        return 1; }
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
done | xargs -P "$JOBS" -n 3 bash -c 'f=$5; [ "$f" = none ] && f=""; run_one "$3" "$4" "$f" "$1" "$2"' _ "$tmp" "$RUN"
echo 'RESULT: row 347 counts ledger, hash agreement and rejection controls reproduced'
