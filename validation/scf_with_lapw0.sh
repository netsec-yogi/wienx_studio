#!/bin/bash
# Run a complete SCF cycle of the original WIEN2k twice, from a struct file: once as it is, once with `wienx lapw0`
# in place of the original lapw0, and print the energies of both. Everything else (init_lapw, lapw1, lapw2, lcore,
# mixer, the run_lapw script) is the original in ../.reference.
# usage: scf_with_lapw0.sh FILE.struct WORKDIR [THREADS]        (init_lapw -b, PBE, RKmax 7, 1000 k-points)
#
# The original lapw0 depends in its last digits on the number of threads (DECISIONS D-017), so the two runs are
# compared as numbers, not as files: converged total energies should agree far below the convergence criterion.
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); n=$(basename "$1" .struct); src=$(realpath "$1"); w=$(realpath -m "$2"); t=${3:-1}
ref=$root/wienx/.reference/wienroot; new=$root/wienx/target/release/wienx
[ -x "$new" ] || { echo "build first: cargo build --release -p wienx-cli"; exit 2; }
# a copy of the program directory in which lapw0 is a wrapper around the new command
alt=$w/wienroot_wienx; rm -rf "$alt"; mkdir -p "$alt"
for f in "$ref"/*; do ln -s "$f" "$alt/$(basename "$f")"; done
rm "$alt/lapw0"
cat > "$alt/lapw0" <<WRAP
#!/bin/bash
# called as: lapw0 lapw0.def, in the directory of the case
case=\$(sed -n "s/^ *20,'\\(.*\\)\\.struct'.*/\\1/p" "\$1")
echo "Error in LAPW0" > lapw0.error
"$new" lapw0 "\$case" > "\$case.output0" 2>&1 || { cat "\$case.output0" >&2; exit 1; }
: > lapw0.error
echo " LAPW0 END" >&2
WRAP
chmod +x "$alt/lapw0"
export SCRATCH=./ EDITOR=cat OMP_NUM_THREADS=$t OPENBLAS_NUM_THREADS=$t OMP_STACKSIZE=256M; ulimit -s unlimited
# One initialisation for both runs: the original dstart of this build does not give the same starting density every
# time (defect D-18, an undefined logical), so two initialisations cannot be compared.
i=$w/init/$n; rm -rf "$w/init"; mkdir -p "$i"; cat "$src" > "$i/$n.struct"
( cd "$i"; export WIENROOT=$ref PATH=$ref:$PATH; init_lapw -b -numk 1000 -rkmax 7 -vxc PBE > init.log 2>&1 )
for kind in original wienx; do
  d=$w/$kind/$n; rm -rf "$w/$kind"; mkdir -p "$w/$kind"; cp -r "$i" "$d"
  if [ $kind = original ]; then W=$ref; else W=$alt; fi
  ( cd "$d"; export WIENROOT=$W PATH=$W:$PATH
    run_lapw -ec 0.000001 -cc 0.00001 -NI > run.log 2>&1 || echo "run_lapw failed for $kind: $(tail -2 run.log | tr '\n' ' ')" )
  echo "$kind: $(grep -c ':ITE' "$d/$n.scf") iterations, $(grep ':ENE' "$d/$n.scf" | tail -1), $(grep ':FER' "$d/$n.scf" | tail -1)"
done
python3 - "$w/original/$n/$n.scf" "$w/wienx/$n/$n.scf" <<'PY'
import sys
def values(path, label):
    return [float(l.split("=")[-1].split()[0]) for l in open(path) if l.startswith(label)]
a, b = sys.argv[1:3]
for label in (":ENE", ":FER", ":DEN"):
    x, y = values(a, label), values(b, label)
    m = min(len(x), len(y))
    print(f"{label}: {len(x)} and {len(y)} values; first iteration differs by {abs(x[0] - y[0]):.1e}, "
          f"largest difference over the common iterations {max(abs(p - q) for p, q in zip(x[:m], y[:m])):.1e}, last values differ by {abs(x[-1] - y[-1]):.1e}")
PY
