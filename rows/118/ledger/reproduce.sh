#!/usr/bin/env bash
# Reproduce both implementations, their hash agreement, the unit tests and
# every negative control under normal and optimized Python.
# Needs uv. Both implementations use requirements.txt
# (sympy 1.14.0, mpmath 1.3.0).
# Python 3.13.  About a minute with JOBS=6.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-3.13}
RUN="uv run --no-project --python $PY --with-requirements $PWD/requirements.txt python"
CONTROLS="drop-Tm-Um-equation row-threshold-72K K-without-c-plus-one mu-scale-ten R-factor-one"
JOBS=${JOBS:-4}
(cd source && sha256sum -c SHA256SUMS)
# destination rows.tsv row 118 pins introduction.tex;instance.tex
row_pins="ea6b033b62d79335d053e25e7bbcb1d2eb9edbac15e6dab29d850f7b20d343df;bfbc5a9eaa0fae35fa0c87f06b8d0248250550e003390a6cce2c5c4a01e94f64"
ours="$(sha256sum source/introduction.tex | cut -d' ' -f1);$(sha256sum source/instance.tex | cut -d' ' -f1)"
[ "$ours" = "$row_pins" ] || { echo "ERROR: source hashes differ from the row pins" >&2; exit 1; }
for file in instance.tex trees.tex soundness.tex consequences.tex introduction.tex completeness.tex; do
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
echo 'RESULT: family 118 bin-packing ledger, hash agreement and rejection controls reproduced'
