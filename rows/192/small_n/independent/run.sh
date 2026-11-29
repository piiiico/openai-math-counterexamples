#!/usr/bin/env bash
# run.sh: build and run the independent implementation of family192_small_n.
#
# Written by a separate Anthropic Claude agent (Claude Code, Opus) from
# ../PROOF.md, ../certificate.json and TASK.md, without seeing ../check.py,
# ../test_check.py, ../make_certificate.py or ../output.txt.
#
# stdout is exactly the stdout of the normal run, to be compared with
# output.txt by the caller, e.g.  bash run.sh 2>/dev/null | diff - output.txt
# The build, self-tests, unit tests, timings and negative controls report on
# stderr. Build products live in a temporary directory removed on exit.
#
# Exit status 0 only if the C self-test and the unit tests pass, the normal
# run exits 0 and ends with "RESULT: holds", and each of the five negative
# controls exits 1 and prints "RESULT: fails" under both python3 and
# python3 -O.
set -u -o pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
CC="${CC:-gcc}"
PY="${PYTHON:-python3}"
export PYTHONDONTWRITEBYTECODE=1   # leave no __pycache__ beside the sources
t_start=$(date +%s.%N)

log() { printf '%s\n' "$*" >&2; }
elapsed() { awk -v a="$1" -v b="$(date +%s.%N)" 'BEGIN { printf "%.1f", b - a }'; }

log "== build: $("$CC" --version | head -n1); $("$PY" --version)"
# F192_CFLAGS=-DF192_SCALAR forces the portable byte-wise path on x86.
"$CC" -std=c11 -O2 -fopenmp -Wall -Wextra -Werror ${F192_CFLAGS:-} -o "$work/f192" "$here/f192.c" \
    || { log "build failed"; exit 1; }

log "== C self-test"
"$work/f192" selftest >&2 || { log "C self-test failed"; exit 1; }

log "== unit tests"
F192_BIN="$work/f192" "$PY" -m unittest discover -s "$here" -p 'test_independent.py' \
    || { log "unit tests failed"; exit 1; }

log "== normal run"
t_normal=$(date +%s.%N)
"$PY" "$here/verify.py" --bin "$work/f192" --save-c-json "$work/c.json" > "$work/normal.out"
status=$?
cat "$work/normal.out"
log "[timing] normal run: $(elapsed "$t_normal") s"
if [ "$status" -ne 0 ] || [ "$(tail -n 1 "$work/normal.out")" != "RESULT: holds" ]; then
    log "normal run did not end with RESULT: holds (exit $status)"
    exit 1
fi

log "== negative controls (each must exit 1 and print RESULT: fails)"
bad=0
for control in no-granularity no-exact-d3 extend-to-n12 tamper-certificate bucket-key-drop; do
    for opt in "" "-O"; do
        if [ "$control" = bucket-key-drop ]; then
            source_args=(--bin "$work/f192")      # reruns the C enumeration with the mutation
        else
            source_args=(--load-c-json "$work/c.json")
        fi
        # shellcheck disable=SC2086
        "$PY" $opt "$here/verify.py" "${source_args[@]}" --negative-control "$control" \
            > "$work/control.out" 2> "$work/control.err"
        st=$?
        if [ "$st" -eq 1 ] && grep -qx 'RESULT: fails' "$work/control.out"; then
            log "control $control (python3 ${opt:-without -O}): exit 1, RESULT: fails"
            grep '^FAIL:' "$work/control.out" | sed 's/^/    /' >&2
        else
            log "control $control (python3 ${opt:-without -O}): exit $st -- NOT DETECTED"
            cat "$work/control.err" >&2
            bad=1
        fi
    done
done
log "[timing] run.sh total: $(elapsed "$t_start") s"
if [ "$bad" -ne 0 ]; then
    log "some negative control was not detected"
    exit 1
fi
log "all checks and controls behave as required"
exit 0
