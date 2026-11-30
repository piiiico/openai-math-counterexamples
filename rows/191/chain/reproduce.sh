#!/usr/bin/env bash
# Reproduce both implementations, their hash agreement, the unit tests and
# every negative control under normal and optimized Python.
# Needs uv; requirements.txt pins sympy 1.14.0 and mpmath 1.3.0 for both
# implementations, Python 3.13.  About 4 minutes with JOBS=6.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-3.13}
RUN="uv run --no-project --python $PY --with-requirements $PWD/requirements.txt python"
CONTROLS="d-even positions-shift base-10 bertrand-467 q-exponent-99 cap-square"
JOBS=${JOBS:-4}
sha256sum -c source/SHA256SUMS
for f in source/build/sections/*.tex; do
    cmp -s "$f" "independent/sections/$(basename "$f")" || {
        echo "ERROR: independent/sections/$(basename "$f") differs from $f" >&2; exit 1; }
done
cmp -s source/lean/ComparatorChallenges-HeilbronnTriangle.lean \
    independent/ComparatorChallenges-HeilbronnTriangle.lean || {
    echo "ERROR: independent Lean comparator copy differs from source/" >&2; exit 1; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# Unit tests (normal and -O) run in the background while the checks run.
$RUN -m unittest -q test_check > "$tmp/tests.log" 2>&1 &
tests_normal=$!
$RUN -O -m unittest -q test_check > "$tmp/tests-O.log" 2>&1 &
tests_opt=$!
$RUN check.py > "$tmp/check.out" 2>/dev/null
cat "$tmp/check.out"
cmp -s "$tmp/check.out" output.txt || {
    echo "ERROR: check.py output differs from output.txt" >&2; exit 1; }
(cd independent && $RUN independent_check.py) > "$tmp/independent.out" 2>/dev/null
cmp -s "$tmp/independent.out" independent/output.txt || {
    echo "ERROR: independent output differs from independent/output.txt" >&2; exit 1; }
pinned=$(sed -n 's/^    "\([0-9a-f]\{64\}\)")$/\1/p' check.py)
[ -n "$pinned" ] || { echo "ERROR: no pinned hash in check.py" >&2; exit 1; }
for file in output.txt independent/output.txt; do
    grep -q "^summary_sha256 = $pinned$" "$file" || {
        echo "ERROR: $file does not carry the pinned summary hash" >&2; exit 1; }
done
# Each control must exit 1 with a clean RESULT: fails, and its stdout must
# equal the committed record in logs/controls/ byte for byte, in both modes.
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
for pid in "$tests_normal" "$tests_opt"; do
    wait "$pid" || { cat "$tmp/tests.log" "$tmp/tests-O.log" >&2;
        echo "ERROR: unit tests failed" >&2; exit 1; }
done
tail -n 1 "$tmp/tests.log"
tail -n 1 "$tmp/tests-O.log"
echo 'RESULT: family 191 parameter-chain ledger, hash agreement and rejection controls reproduced'
