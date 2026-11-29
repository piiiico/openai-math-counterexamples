#!/usr/bin/env bash
# Standard-library reproduction. Set INDEPENDENT=1 to also build and run the C
# implementation in independent/ (needs gcc) and compare its canonical hash.
set -euo pipefail
cd "$(dirname "$0")"
CONTROLS="no-granularity no-exact-d3 extend-to-n12 tamper-certificate wrong-top-coefficient bucket-key-drop"
(cd source && sha256sum -c SHA256SUMS)
python3 make_certificate.py --stdout | cmp -s - certificate.json || {
    echo "ERROR: make_certificate.py does not regenerate certificate.json" >&2; exit 1; }
python3 -m unittest discover -s . -p 'test_*.py'
python3 -O -m unittest discover -s . -p 'test_*.py'
out=$(python3 check.py 2>/dev/null)
printf '%s\n' "$out"
printf '%s\n' "$out" | cmp -s - output.txt || {
    echo "ERROR: check.py output differs from output.txt" >&2; exit 1; }
for control in $CONTROLS; do
    for flag in "" -O; do
        status=0
        out=$(python3 $flag check.py --negative-control "$control" 2>/dev/null) || status=$?
        if [ "$status" -ne 1 ] || ! grep -q '^RESULT: fails$' <<< "$out"; then
            echo "ERROR: negative control $control ${flag:-(normal)} exited $status without RESULT: fails" >&2
            exit 1
        fi
    done
done
if [ "${INDEPENDENT:-0}" = 1 ]; then
    ind=$(bash independent/run.sh 2>/dev/null)
    printf '%s\n' "$ind" | cmp -s - independent/output.txt || {
        echo "ERROR: independent output differs from independent/output.txt" >&2; exit 1; }
    pinned=$(sed -n 's/^EXPECTED_CANONICAL_SHA256 = "\([0-9a-f]*\)"$/\1/p' check.py)
    [ -n "$pinned" ] && grep -q "$pinned" independent/output.txt || {
        echo "ERROR: independent canonical hash differs from check.py's pin" >&2; exit 1; }
    echo 'independent C implementation reproduced; canonical hashes agree'
fi
echo 'RESULT: family 192 small-n bounds and rejection controls reproduced'
