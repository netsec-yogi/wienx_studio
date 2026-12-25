#!/bin/bash
# Run an SCF cycle of WIEN2k with its default mixer (MSR1) and keep, for every call of mixer, the files it
# read (WORKDIR/rec/N/in) and the files it wrote (WORKDIR/rec/N/out), with the state files case.broyd*.
# The recorded calls are the reference for single steps of the multisecant mixer: each can be repeated from
# exactly the state the original had.
# usage: record_mixer.sh FILE.struct WORKDIR MIXER [ITERATIONS]
#   MIXER: the mixer binary to record, e.g. the comparison build of compare_mixer.py
#          (WORKDIR_OF_COMPARE_MIXER/dump_mixer/SRC_mixer/mixer, linked with WIEN2k's own BLAS, DECISIONS D-025)
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); n=$(basename "$1" .struct); src=$(realpath "$1"); w=$(realpath -m "$2"); mixer=$(realpath "$3"); it=${4:-40}
ref=$root/wienx/.reference/wienroot
alt=$w/wienroot_rec; rm -rf "$alt" "$w/rec" "$w/$n"; mkdir -p "$alt" "$w/rec" "$w/$n"
for f in "$ref"/*; do ln -s "$f" "$alt/$(basename "$f")"; done
rm "$alt/mixer"
cat > "$alt/mixer" <<WRAP
#!/bin/bash
# called as: mixer mixer.def, in the directory of the case
case=\$(sed -n "s/^ *20,'\\(.*\\)\\.struct'.*/\\1/p" "\$1")
k=\$(( \$(ls "$w/rec" | wc -l) + 1 )); d="$w/rec/\$k"; mkdir -p "\$d/in" "\$d/out"
for e in struct inm inc scf clmval clmcor clmsc clmsum_old in1 in1c; do [ -e "\$case.\$e" ] && cp "\$case.\$e" "\$d/in/"; done
cp "\$case".broyd* "\$d/in/" 2>/dev/null
"$mixer" "\$1"; status=\$?
for e in struct clmsum scfm in1 in1c; do [ -e "\$case.\$e" ] && cp "\$case.\$e" "\$d/out/"; done
cp "\$case".broyd* "\$d/out/" 2>/dev/null
exit \$status
WRAP
chmod +x "$alt/mixer"
export SCRATCH=./ EDITOR=cat OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=256M; ulimit -s unlimited
cat "$src" > "$w/$n/$n.struct"
( cd "$w/$n"; export WIENROOT=$ref PATH=$ref:$PATH; init_lapw -b -numk 1000 -rkmax 7 -vxc PBE > init.log 2>&1
  export WIENROOT=$alt PATH=$alt:$PATH
  run_lapw -ec 0.000001 -cc 0.00001 -i "$it" -NI > run.log 2>&1 || echo "run_lapw: $(tail -2 run.log | tr '\n' ' ')" )
echo "$(ls "$w/rec" | wc -l) calls of mixer recorded in $w/rec; $(grep ':ENE' "$w/$n/$n.scf" | tail -1)"
