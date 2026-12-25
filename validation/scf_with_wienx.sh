#!/bin/bash
# Run a complete SCF cycle of the original WIEN2k twice, from a struct file: once as it is, once with commands of
# WienX in place of the original programs named, and print the energies of both. Everything else (init_lapw,
# lcore, mixer, the run_lapw script) is the original in ../.reference.
# usage: scf_with_wienx.sh FILE.struct WORKDIR PROGRAMS [THREADS]     (init_lapw -b, PBE, RKmax 7, 1000 k-points)
#   PROGRAMS: a list of lapw0, lapw1, lapw2, lcore, mixer with commas   (lapw1 stands for lapw1 and lapw1c, lapw2
#   likewise; with mixer both runs mix with PRATT, the only scheme of wienx mixer so far)
#
# The original programs depend in their last digits on the number of threads (DECISIONS D-017) and lapw1 leaves
# sums to BLAS and the eigenvectors to LAPACK (D-021, D-022), so the two runs are compared as numbers, not as
# files: converged total energies should agree far below the convergence criterion.
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); n=$(basename "$1" .struct); src=$(realpath "$1"); w=$(realpath -m "$2"); programs=$3; t=${4:-1}
ref=$root/wienx/.reference/wienroot; new=$root/wienx/target/release/wienx
[ -x "$new" ] || { echo "build first: cargo build --release -p wienx-cli"; exit 2; }
[ -n "$programs" ] || { echo "name the programs to replace: a list of lapw0, lapw1, lapw2, lcore, mixer with commas"; exit 2; }
# a copy of the program directory in which the programs named are wrappers around the new commands
alt=$w/wienroot_wienx; rm -rf "$alt"; mkdir -p "$alt"
for f in "$ref"/*; do ln -s "$f" "$alt/$(basename "$f")"; done
wrapper() {   # name of the original program, command of wienx, its options, name of the output file
  rm "$alt/$1"
  cat > "$alt/$1" <<WRAP
#!/bin/bash
# called as: $1 $1.def, in the directory of the case
case=\$(sed -n "s/^ *20,'\\(.*\\)\\.struct'.*/\\1/p" "\$1")
echo "Error in ${2^^}" > "\${1%.def}.error"
"$new" $2 "\$case" $3 > "\$case.$4.wienx" 2>&1 || { cat "\$case.$4.wienx" >&2; exit 1; }
: > "\${1%.def}.error"
echo " ${2^^} END" >&2
WRAP
  chmod +x "$alt/$1"
}
for p in ${programs//,/ }; do
  case $p in
    lapw0) wrapper lapw0 lapw0 "" output0 ;;
    lapw1) wrapper lapw1 lapw1 "" log1; wrapper lapw1c lapw1 "-c" log1 ;;
    lapw2) wrapper lapw2 lapw2 "" log2; wrapper lapw2c lapw2 "-c" log2 ;;
    lcore) wrapper lcore lcore "" logc ;;
    mixer) wrapper mixer mixer "" logm; pratt=1 ;;
    *) echo "cannot replace $p"; exit 2 ;;
  esac
done
export SCRATCH=./ EDITOR=cat OMP_NUM_THREADS=$t OPENBLAS_NUM_THREADS=$t OMP_STACKSIZE=256M; ulimit -s unlimited
# One initialisation for both runs: the original dstart of this build does not give the same starting density every
# time (defect D-18, an undefined logical), so two initialisations cannot be compared.
i=$w/init/$n; rm -rf "$w/init"; mkdir -p "$i"; cat "$src" > "$i/$n.struct"
( cd "$i"; export WIENROOT=$ref PATH=$ref:$PATH; init_lapw -b -numk 1000 -rkmax 7 -vxc PBE > init.log 2>&1 )
# wienx mixer has straight mixing only: then both runs use it (PRATT with the factor of case.inm)
# and more iterations are allowed, because straight mixing with the factor 0.2 needs many
limit=40; [ -z "$pratt" ] || { sed -i '1s/^...../PRATT/' "$i/$n.inm"; limit=200; }
for kind in original wienx; do
  d=$w/$kind/$n; rm -rf "$w/$kind"; mkdir -p "$w/$kind"; cp -r "$i" "$d"
  if [ $kind = original ]; then W=$ref; else W=$alt; fi
  start=$(date +%s)
  ( cd "$d"; export WIENROOT=$W PATH=$W:$PATH
    run_lapw -ec 0.000001 -cc 0.00001 -i $limit -NI > run.log 2>&1 || echo "run_lapw failed for $kind: $(tail -2 run.log | tr '\n' ' ')" )
  echo "$kind: $(grep -c ':ITE' "$d/$n.scf") iterations in $(( $(date +%s) - start )) s, $(grep ':ENE' "$d/$n.scf" | tail -1), $(grep ':FER' "$d/$n.scf" | tail -1)"
done
python3 - "$w/original/$n/$n.scf" "$w/wienx/$n/$n.scf" <<'PY'
import sys
def values(path, label):
    return [float(l.split("=")[-1].split()[0]) for l in open(path) if l.startswith(label)]
a, b = sys.argv[1:3]
for label in (":ENE", ":FER", ":DEN", ":SUM", ":GAP"):
    x, y = values(a, label), values(b, label)
    m = min(len(x), len(y))
    if not m: continue
    print(f"{label}: {len(x)} and {len(y)} values; first iteration differs by {abs(x[0] - y[0]):.1e}, "
          f"largest difference over the common iterations {max(abs(p - q) for p, q in zip(x[:m], y[:m])):.1e}, last values differ by {abs(x[-1] - y[-1]):.1e}")
PY
