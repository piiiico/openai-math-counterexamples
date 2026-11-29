#!/bin/bash
#CLAB cpus=24 ram=24 est=55m
# Portfolio: cadical 2.1.3 (rel-2.1.3, f13d744) on three m=3 instances, several seeds/presets, no proofs.
cd "$(dirname "$0")"
mkdir -p res
ls; (cd src && ./configure >/dev/null 2>&1 && make -j8 >/dev/null 2>&1) && cp src/build/cadical ./cadical || { echo build failed; exit 1; }
echo "::clab::metric built=1"
for inst in m3_h0_1 m3_h-1_1 m3_h-2_2; do
  for cfg in "--seed=1" "--seed=2" "--seed=3" "--unsat" "--unsat --seed=7" "--sat" "--sat --seed=5" "--seed=11 --chrono=0"; do
    tag="$inst.$(echo $cfg | tr -d ' =-')"
    (timeout 3200 ./cadical -q $cfg $inst.cnf > res/$tag.out 2>&1; echo "exit $? cfg=$cfg" >> res/$tag.out; grep -h "^s " res/$tag.out | sed "s/^/::clab::metric $tag /") &
  done
done
wait
for f in res/*.out; do echo "$f: $(grep -h '^s \|^exit' $f | tr '\n' ' ')"; done
