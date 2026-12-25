#!/bin/bash
# lapw1 and lapw2 of WienX with one thread and with several: the files they write must be the same bytes.
# lapw1 works on several k-points at the same time and lapw2 on several atoms (DECISIONS D-041); neither may
# change a number.
# usage: compare_threads.sh CASEDIR WORKDIR [THREADS...]    (default 2 5 28)
# CASEDIR: the directory of a calculation after its initialisation and lapw0 (case.vsp must be there); the
# case is named after it. Nothing in CASEDIR is changed.
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); new=${WIENX_BIN:-$root/wienx/target/release/wienx}
src=$(realpath "$1"); w=$(realpath -m "$2"); shift 2; n=$(basename "$src")
threads=${*:-2 5 28}
[ -x "$new" ] || { echo "build first: cargo build --release -p wienx-cli"; exit 2; }
[ -s "$src/$n.vsp" ] || { echo "$src/$n.vsp is missing: run the initialisation and lapw0 first"; exit 2; }
c=""; [ -s "$src/$n.in1c" ] && [ ! -s "$src/$n.in1" ] && c=-c
written="vector energy scf1 output1 nsh scf2 weight clmval"
failed=0
for t in 1 $threads; do
  d=$w/$t/$n; rm -rf "$w/$t"; mkdir -p "$d"
  for f in struct in1 in1c in2 in2c klist kgen vsp vns; do [ -e "$src/$n.$f" ] && cp "$src/$n.$f" "$d/"; done
  start=$(date +%s.%N)
  ( cd "$d"; export OMP_NUM_THREADS=$t; "$new" lapw1 "$n" $c > lapw1.log 2>&1; "$new" lapw2 "$n" $c > lapw2.log 2>&1 ) \
    || { echo "$t threads: a program stopped: $(tail -1 "$d/lapw1.log" "$d/lapw2.log" | tr '\n' ' ')"; exit 1; }
  line="$t threads: $(printf '%.1f' "$(echo "$(date +%s.%N) - $start" | bc)") s"
  if [ "$t" != 1 ]; then
    for f in $written; do
      cmp -s "$w/1/$n/$n.$f" "$d/$n.$f" || { line="$line, case.$f DIFFERS"; failed=1; }
    done
    [ $failed = 0 ] && line="$line, all files identical to those of one thread"
  fi
  echo "$line"
done
exit $failed
