#!/usr/bin/env bash
# Standard-library reproduction of the family 132 parameter substitution checks.
set -euo pipefail
cd "$(dirname "$0")"
CONTROLS="t-16 r-manuscript M-9-pow-d eps-3-pow-d t-h-plus-1 anchor-shift"
INDEPENDENT_CONTROLS="t-16 r-manuscript M-9-pow-d eps-3-pow-d"
(cd source && sha256sum -c SHA256SUMS)
python3 -m unittest discover -s . -p 'test_*.py'
python3 -O -m unittest discover -s . -p 'test_*.py'
(cd independent && python3 -m unittest discover -s . -p 'test_*.py' && python3 -O -m unittest discover -s . -p 'test_*.py')
for flag in "" -O; do
    python3 $flag check.py | cmp -s - output.txt || {
        echo "ERROR: check.py ${flag:-(normal)} output differs from output.txt" >&2; exit 1; }
    (cd independent && python3 $flag independent_check.py) | cmp -s - independent/output.txt || {
        echo "ERROR: independent output ${flag:-(normal)} differs from independent/output.txt" >&2; exit 1; }
done
pinned=$(sed -n 's/^EXPECTED_SUMMARY_SHA256 = "\([0-9a-f]*\)"$/\1/p' check.py)
grep -q "^sha256(summary) = $pinned$" output.txt || {
    echo "ERROR: check.py summary hash differs from its pin" >&2; exit 1; }
grep -q "^sha256(summary) = $pinned$" independent/output.txt || {
    echo "ERROR: independent summary hash differs from check.py's pin" >&2; exit 1; }
for control in $CONTROLS; do
    for flag in "" -O; do
        status=0
        out=$(python3 $flag check.py --negative-control "$control" 2>/dev/null) || status=$?
        if [ "$status" -ne 1 ] || ! grep -q '^RESULT: fails$' <<< "$out"; then
            echo "ERROR: control $control ${flag:-(normal)} exited $status without RESULT: fails" >&2
            exit 1
        fi
    done
done
for control in $INDEPENDENT_CONTROLS; do
    for flag in "" -O; do
        status=0
        out=$(cd independent && python3 $flag independent_check.py --negative-control "$control" 2>/dev/null) || status=$?
        if [ "$status" -ne 1 ] || ! grep -q '^RESULT: fails$' <<< "$out"; then
            echo "ERROR: independent control $control ${flag:-(normal)} exited $status" >&2
            exit 1
        fi
    done
done
cat output.txt
echo "RESULT: family 132 parameter substitution checks, hash agreement and rejection controls reproduced"
