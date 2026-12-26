#!/bin/bash
# Run a complete SCF cycle twice from a struct file: with WIEN2k (run_lapw and its programs, unchanged) and with
# WienX alone (wienx scf: its own control, lapw0, lapw1, lapw2, lcore and mixer), and compare the records.
# Only the initialisation (init_lapw of WIEN2k) is shared. Both runs mix with PRATT (many iterations), or,
# with SCHEME=MSR1 in the environment, with the multisecant scheme that init_lapw puts into case.inm.
# With RESTART=N both first stop after N iterations and are then started again in the same directory: the way
# a calculation is continued (the history of the mixer starts anew, the record goes on). With KEEP=1 as well
# the second start keeps the history of the mixer (-NI): the way a calculation stopped by .stop is continued.
# usage: scf_alone.sh FILE.struct WORKDIR [THREADS]     (init_lapw -b, PBE, RKmax 7, 1000 k-points)
# INIT in the environment: further options for init_lapw, such as INIT="-fermit 0.004" for the broadening by a
# Fermi function (TEMP in case.in2) or "-fermits 0.004" (TEMPS); NUMK: another number of k-points.
# SP=1 in the environment: a spin-polarized calculation (init_lapw -sp, runsp_lapw; wienx scf finds the
# densities of both spins and runs the spin-polarized cycle); the magnetic moments are compared as well.
# MOMENTS in the environment (with SP=1): one letter for each atom of the struct file, u, d or n; the
# configurations are then those of instgen_lapw -ask with these answers (an antiferromagnetic start), and a
# second initialisation by `wienx init -sp -moments` must leave the same files.
# FSM=M in the environment (with SP=1): a fixed spin moment of M Bohr magnetons in the cell (runfsm_lapw -m M and
# wienx scf -fsm M); the inputs of lapw2 for the two spins (case.in2up, case.in2dn) must be the same files.
# AFM in the environment (with SP=1 and MOMENTS): an antiferromagnet whose spin down follows from spin up by a
# symmetry operation (runafm_lapw and wienx scf -afm). The value is the operation as afminput asks for it, three
# lines "R R R T" separated by ";" (for bcc Cr: AFM="1 0 0 0.5;0 1 0 0.5;0 0 1 0.5"); afminput of WIEN2k
# writes case.inclmcopy from it for both runs.
# DSTART in the environment: a dstart of WIEN2k to use in place of the one of the reference, for a case with the
# file .lcore: there run_lapw calls dstart -lcore in every iteration, and the unchanged dstart never defines its
# variable tau_mode (docs/NUMERICAL_ALGORITHMS.md D-18), so that it superposes the core densities in one of two
# ways, from one call to the next. compare_dstart.py builds the dstart with tau_mode defined: WORKDIR/fixed_dstart.
#
# The unchanged programs of WIEN2k differ from WienX in last digits (DECISIONS D-017, D-021, D-022, D-025), so
# the records are compared as numbers; the count of differing lines of case.scf is printed as well.
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); n=$(basename "$1" .struct); src=$(realpath "$1"); w=$(realpath -m "$2"); t=${3:-1}
ref=$root/wienx/.reference/wienroot; new=${WIENX_BIN:-$root/wienx/target/release/wienx}
[ -x "$new" ] || { echo "build first: cargo build --release -p wienx-cli"; exit 2; }
if [ -n "$DSTART" ]; then
  [ -x "$DSTART" ] || { echo "DSTART is not a program: $DSTART"; exit 2; }
  rm -rf "$w/wienroot"; mkdir -p "$w/wienroot"
  for f in "$ref"/*; do [ "$(basename "$f")" = dstart ] || ln -s "$f" "$w/wienroot/"; done
  cp "$(realpath "$DSTART")" "$w/wienroot/dstart"; ref=$w/wienroot
fi
if [ -n "$SP" ]; then sp=-sp; run=runsp_lapw; else sp=; run=run_lapw; fi
if [ -n "$FSM" ]; then run="runfsm_lapw -m $FSM"; fi
if [ -n "$AFM" ]; then run=runafm_lapw; fi
export SCRATCH=./ EDITOR=cat OMP_NUM_THREADS=$t OPENBLAS_NUM_THREADS=$t OMP_STACKSIZE=256M; ulimit -s unlimited
i=$w/init/$n; rm -rf "$w/init"; mkdir -p "$i"; cat "$src" > "$i/$n.struct"
if [ -n "$MOMENTS" ]; then
  ( cd "$i"; export WIENROOT=$ref PATH=$ref:$PATH; echo "$MOMENTS" | fold -w1 | instgen_lapw -s -ask > instgen.log 2>&1 )
fi
( cd "$i"; export WIENROOT=$ref PATH=$ref:$PATH; init_lapw -b $sp -numk "${NUMK:-1000}" -rkmax 7 -vxc PBE $INIT > init.log 2>&1 )
if [ -n "$MOMENTS" ]; then
  j=$w/init_wienx/$n; rm -rf "$w/init_wienx"; mkdir -p "$j"; cat "$src" > "$j/$n.struct"
  ( cd "$j"; "$new" init "$n" $sp -moments "$MOMENTS" -numk "${NUMK:-1000}" -rkmax 7 -vxc PBE $INIT > init.log 2>&1 ) || echo "wienx init ended with an error: $(tail -1 "$j/init.log")"
  same=0; other=
  for e in struct inst in0 in1 in1c in2 in2c inc inm inq klist kgen clmsum clmup clmdn; do
    [ -e "$i/$n.$e" ] || continue
    if cmp -s "$i/$n.$e" "$j/$n.$e"; then same=$((same+1)); else other="$other $e"; fi
  done
  echo "init with the moments $MOMENTS: $same files of init_lapw and wienx init identical; different:${other:- none}"
fi
if [ -n "$AFM" ]; then
  ( cd "$i"; export WIENROOT=$ref PATH=$ref:$PATH; echo "$AFM" | tr ';' '\n' | x afminput > afminput.log 2>&1; cp "$n.inclmcopy_st" "$n.inclmcopy" )
  [ -s "$i/$n.inclmcopy" ] || { echo "afminput wrote no rules: $(tail -3 "$i/afminput.log")"; exit 2; }
fi
[ "${SCHEME:-PRATT}" = PRATT ] && sed -i '1s/^...../PRATT/' "$i/$n.inm"
for kind in original wienx; do
  d=$w/$kind/$n; rm -rf "$w/$kind"; mkdir -p "$w/$kind"; cp -r "$i" "$d"
  start=$(date +%s)
  if [ $kind = original ]; then
    ( cd "$d"; export WIENROOT=$ref PATH=$ref:$PATH
      # a run that ends early and is started again, as a user continues it (the second start removes the
      # history of the mixer, after waiting 60 s for an answer)
      if [ -n "$RESTART" ]; then $run -ec 0.000001 -cc 0.00001 -i "$RESTART" -NI > first.log 2>&1 || true; keep=${KEEP:+-NI}; else keep=-NI; fi
      $run -ec 0.000001 -cc 0.00001 -i 200 $keep > run.log 2>&1 || echo "$run ended with an error: $(tail -2 run.log | tr '\n' ' ')" )
  else
    ( cd "$d"; if [ -n "$RESTART" ]; then "$new" scf "$n" ${FSM:+-fsm $FSM} ${AFM:+-afm} -ec 0.000001 -cc 0.00001 -i "$RESTART" > first.log 2>&1 || true; fi
      "$new" scf "$n" ${FSM:+-fsm $FSM} ${AFM:+-afm} -ec 0.000001 -cc 0.00001 -i 200 ${RESTART:+${KEEP:+-NI}} > run.log 2>&1 || echo "wienx scf did not converge: $(tail -1 run.log)" )
  fi
  echo "$kind: $(grep -c ':ITE' "$d/$n.scf") iterations in $(( $(date +%s) - start )) s, $(grep ':ENE' "$d/$n.scf" | tail -1), $(grep ':FER' "$d/$n.scf" | tail -1)"
done
python3 - "$w/original/$n/$n.scf" "$w/wienx/$n/$n.scf" <<'PY'
import sys
def values(path, label):
    # the number after the last "=", or the last one of a line without (:DIS)
    return [float(l.split("=")[-1].split()[0] if "=" in l else l.split()[-1]) for l in open(path, errors="replace") if l.startswith(label)]
def lines(path):
    return [l for l in open(path, errors="replace") if ":LABEL" not in l]
a, b = sys.argv[1:3]
for label in (":ENE", ":FER", ":DEN", ":SUM", ":GAP", ":MMTOT", ":MMI001", ":MMI002", ":MMI003", ":DIS"):
    x, y = values(a, label), values(b, label)
    m = min(len(x), len(y))
    if not m: continue
    print(f"{label}: {len(x)} and {len(y)} values; first iteration differs by {abs(x[0] - y[0]):.1e}, "
          f"largest difference over the common iterations {max(abs(p - q) for p, q in zip(x[:m], y[:m])):.1e}, last values differ by {abs(x[-1] - y[-1]):.1e}")
x, y = lines(a), lines(b)
import difflib
changed = sum(1 for l in difflib.unified_diff(x, y, lineterm="", n=0) if l.startswith("-") and not l.startswith("---"))
print(f"case.scf: {len(x)} and {len(y)} lines without the labels; {changed} lines of the original are not in the other record as they stand")
PY
if [ -n "$FSM" ]; then
  for e in in2up in2dn in2cup in2cdn in2 in2c in2_fsm; do
    [ -e "$w/original/$n/$n.$e" ] || continue
    cmp -s "$w/original/$n/$n.$e" "$w/wienx/$n/$n.$e" && echo "$n.$e: identical" || echo "$n.$e: DIFFERENT"
  done
fi
head -1 "$w/original/$n/$n.in1"* "$w/wienx/$n/$n.in1"* | grep EF=
