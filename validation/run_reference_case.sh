#!/bin/bash
# Run the original WIEN2k (../wienx/.reference) from a struct file to a converged SCF.
# usage: run_reference_case.sh FILE.struct WORKDIR [THREADS]     (init_lapw -b, PBE, RKmax 7, 1000 k-points)
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); n=$(basename "$1" .struct); src=$(realpath "$1"); d=$2/$n; t=${3:-4}
mkdir -p "$d/scratch"; d=$(realpath "$d"); cat "$src" > "$d/$n.struct"; cd "$d"
export WIENROOT=$root/wienx/.reference/wienroot PATH=$root/wienx/.reference/wienroot:$PATH SCRATCH=$d/scratch/ EDITOR=cat
export OMP_NUM_THREADS=$t OPENBLAS_NUM_THREADS=$t OMP_STACKSIZE=256M; ulimit -s unlimited
init_lapw -b -numk 1000 -rkmax 7 -vxc PBE > init.log 2>&1
run_lapw -ec 0.000001 -cc 0.00001 -NI > run.log 2>&1
grep -E ':ENE|:FER' "$n.scf" | tail -2
