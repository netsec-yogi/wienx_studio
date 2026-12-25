#!/bin/bash
# Run an SCF cycle of WIEN2k with its default mixer (MSR1) and keep, for every call of mixer, the files it
# read (WORKDIR/rec/N/in) and the files it wrote (WORKDIR/rec/N/out), with the state files case.broyd*.
# The recorded calls are the reference for single steps of the multisecant mixer: each can be repeated from
# exactly the state the original had.
# usage: [INIT=DIRECTORY] [SP=1] record_mixer.sh FILE.struct WORKDIR MIXER [ITERATIONS [again]]
#   SP=1:  a spin-polarized calculation (init_lapw -sp, runsp_lapw); the files of both spins are kept.
#   again: after the cycle has ended, run it once more from the converged density with a new history and
#          keep the calls of that second cycle only (the first ones go to WORKDIR/rec_first). The mixer then
#          starts in its restart mode and leaves the files .BLim and .Restart for its second call.
#   MIXER: the mixer binary to record, e.g. the comparison build of compare_mixer.py
#          (WORKDIR_OF_COMPARE_MIXER/dump_mixer/SRC_mixer/mixer, linked with WIEN2k's own BLAS, DECISIONS D-025)
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); n=$(basename "$1" .struct); src=$(realpath "$1"); w=$(realpath -m "$2"); mixer=$(realpath "$3"); it=${4:-40}; again=${5:-}
ref=$root/wienx/.reference/wienroot
if [ -n "$SP" ]; then sp=-sp; run=runsp_lapw; else sp=; run=run_lapw; fi
alt=$w/wienroot_rec; rm -rf "$alt" "$w/rec" "$w/$n"; mkdir -p "$alt" "$w/rec" "$w/$n"
for f in "$ref"/*; do ln -s "$f" "$alt/$(basename "$f")"; done
rm "$alt/mixer"
cat > "$alt/mixer" <<WRAP
#!/bin/bash
# called as: mixer mixer.def, in the directory of the case
case=\$(sed -n "s/^ *20,'\\(.*\\)\\.struct'.*/\\1/p" "\$1")
k=\$(( \$(ls "$w/rec" | wc -l) + 1 )); d="$w/rec/\$k"; mkdir -p "\$d/in" "\$d/out"
for e in struct inm inc incup incdn scf clmval clmcor clmsc clmsum_old in1 in1c clmvalup clmvaldn clmcorup clmcordn clmscup clmscdn clmup_old clmdn_old; do [ -e "\$case.\$e" ] && cp "\$case.\$e" "\$d/in/"; done
cp "\$case".broyd* .Restart .BLim "\$d/in/" 2>/dev/null
"$mixer" "\$1"; status=\$?
for e in struct clmsum clmup clmdn scfm in1 in1c; do [ -e "\$case.\$e" ] && cp "\$case.\$e" "\$d/out/"; done
cp "\$case".broyd* .Restart .BLim "\$d/out/" 2>/dev/null
exit \$status
WRAP
chmod +x "$alt/mixer"
export SCRATCH=./ EDITOR=cat OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=256M; ulimit -s unlimited
cat "$src" > "$w/$n/$n.struct"
( cd "$w/$n"; export WIENROOT=$ref PATH=$ref:$PATH
  # INIT: a directory that init_lapw has prepared already (the plane-wave part of the density of dstart is not
  # the same in every run of the original, defect D-18, so a cycle can only be repeated from the same files)
  if [ -n "$INIT" ]; then cp "$INIT"/* .; else init_lapw -b $sp -numk "${NUMK:-1000}" -rkmax 7 -vxc PBE > init.log 2>&1; fi
  export WIENROOT=$alt PATH=$alt:$PATH
  $run -ec 0.000001 -cc 0.00001 -i "$it" -NI > run.log 2>&1 || echo "$run: $(tail -2 run.log | tr '\n' ' ')"
  if [ -n "$again" ]; then
    rm -rf "$w/rec_first"; mv "$w/rec" "$w/rec_first"; mkdir "$w/rec"
    $run -ec 0.000001 -cc 0.00001 -i "$it" > run2.log 2>&1 || echo "$run: $(tail -2 run2.log | tr '\n' ' ')"
  fi )
echo "$(ls "$w/rec" | wc -l) calls of mixer recorded in $w/rec; $(grep ':ENE' "$w/$n/$n.scf" | tail -1)"
