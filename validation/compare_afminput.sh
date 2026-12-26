#!/bin/bash
# afminput of WienX (the rules of an antiferromagnet, case.inclmcopy_st) against the original, and both against
# the densities: after an initialisation with moments up and down, case.clmdn of dstart has to be what clmcopy
# makes of case.clmup with the rules (afminput_density.py).
#
# Cases: the three test cases that come with afminput (Cr, CuO, NiO; the densities of CuO are a pair), and four structures
# of validation/reference/magnetism that `wienx init -sp -moments` prepares: bcc Cr, FeF2 in the primitive
# tetragonal cell and in the base-centred cell of the WIEN2k example, hexagonal MnTe.
#
# The original is run unchanged and with its defect D-33 mended (the translations move with the rotations when
# the identity is put first; docs/NUMERICAL_ALGORITHMS.md). Expected:
#   Cr, NiO, MnTe          identical to the unchanged original
#   CuO                    identical to the mended original; the rules of the unchanged one fail on the densities
#   FeF2, primitive cell   different from both (D-34: the original ignores the local rotation matrices); the
#                          rules of the original fail on the densities of the F atoms, those of WienX do not
#   FeF2, base-centred     the original stops (it knows the centrings F and B only)
# For every case with a pair of densities the operation is also looked for by the program (-find) instead of
# given, and the rules made for the operation found are tested on the densities in the same way.
# usage: compare_afminput.sh WORKDIR [-golden]     (-golden: write the small files of four cases to
#                                                   validation/golden/afminput for the tests of the crate)
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); w=$(realpath -m "$1"); new=${WIENX_BIN:-$root/wienx/target/release/wienx}
ref=$root/wienx/.reference; tests=$ref/SRC_afminput/afminput_test; here=$root/wienx/validation
[ -x "$ref/SRC_afminput/afminput" ] || { echo "build the reference first (.reference/build_reference.sh)"; exit 2; }
[ -x "$new" ] || { echo "build first: cargo build --release -p wienx-cli"; exit 2; }
if [ ! -x "$ref/SRC_afminput_fixed/afminput" ]; then
  rm -rf "$ref/SRC_afminput_fixed"; cp -r "$ref/SRC_afminput" "$ref/SRC_afminput_fixed"; chmod -R u+w "$ref/SRC_afminput_fixed"
  ( cd "$ref/SRC_afminput_fixed"; rm -f ./*.o afminput
    python3 - <<'PY'
text = open("afminput.f").read()
old = """ 1002  do j=iunit,2,-1
                do j1=1,3
                do j2=1,3
                        lsym(j1,j2,j)=lsym(j1,j2,j-1)
                enddo
                enddo
       enddo
"""
new = """ 1002  tau0save1=tau(1,iunit)
       tau0save2=tau(2,iunit)
       tau0save3=tau(3,iunit)
       do j=iunit,2,-1
                do j1=1,3
                tau(j1,j)=tau(j1,j-1)
                do j2=1,3
                        lsym(j1,j2,j)=lsym(j1,j2,j-1)
                enddo
                enddo
       enddo
       tau(1,1)=tau0save1
       tau(2,1)=tau0save2
       tau(3,1)=tau0save3
"""
assert text.count(old) == 1, "the reordering of afminput.f was not found"
open("afminput.f", "w").write(text.replace(old, new))
PY
    make FC=gfortran CC=gcc FGEN= LDFLAGS= LIBS= R_LIBS= \
      FOPT="-ffree-form -O2 -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch" > build.log 2>&1 )
fi
export OMP_NUM_THREADS=${THREADS:-2}
original() { # DIR CASE PROGRAM   (the answers on standard input)
  ( cd "$1"; n=$2
    printf "14,'%s.outputafminput','unknown','formatted',0\n15,'%s.inclmcopy_st','unknown','formatted',0\n16,'%s.clmup','old','formatted',0\n17,'%s.clmdn','old','formatted',0\n20,'%s.struct','old','formatted',0\n21,'%s.struct_supergroup','unknown','formatted',0\n" "$n" "$n" "$n" "$n" "$n" "$n" > afminput.def
    "$3" afminput.def > afminput.log 2>&1 || true )
}
densities() { # DIR CASE
  ( cd "$1"; n=$2
    [ -s "$n.inclmcopy_st" ] || { echo "no rules written"; exit 0; }
    cp "$n.clmdn" clmdn.expected; cp "$n.inclmcopy_st" "$n.inclmcopy"
    if "$new" clmcopy "$n" -sum > clmcopy.log 2>&1; then python3 "$here/afminput_density.py" clmdn.expected "$n.clmdn"
    else echo "clmcopy refuses the rules: $(tail -1 clmcopy.log | cut -c1-160)"; fi
    cp clmdn.expected "$n.clmdn" )
}
compare() { # NAME CASE SOURCEDIR ANSWERS WIENX-OPTIONS...
  local name=$1 n=$2 src=$3 answers=$4; shift 4
  local d=$w/$name; rm -rf "$d"
  for k in original mended wienx; do
    mkdir -p "$d/$k"; cp "$src/$n.struct" "$src/$n.clmup" "$src/$n.clmdn" "$d/$k/"
    [ -s "$src/$n.struct_supergroup" ] && cp "$src/$n.struct_supergroup" "$d/$k/"
  done
  printf "$answers" | original "$d/original" "$n" "$ref/SRC_afminput/afminput"
  printf "$answers" | original "$d/mended" "$n" "$ref/SRC_afminput_fixed/afminput"
  ( cd "$d/wienx"; "$new" afminput "$n" "$@" > afminput.log 2>&1 ) || { echo "$name: wienx afminput failed: $(tail -1 "$d/wienx/afminput.log")"; return 0; }
  same() { if [ ! -s "$d/$1/$n.inclmcopy_st" ]; then echo "wrote nothing"; elif cmp -s "$d/$1/$n.inclmcopy_st" "$d/wienx/$n.inclmcopy_st"; then echo identical; else echo DIFFERENT; fi; }
  echo "$name: $(wc -l < "$d/wienx/$n.inclmcopy_st") lines; unchanged original: $(same original); mended original: $(same mended)"
  if [ -z "$shipped" ]; then
    echo "   rules of WienX on the densities:        $(densities "$d/wienx" "$n")"
    echo "   rules of the original on the densities: $(densities "$d/original" "$n")"
    # the operation not given but looked for (wienx afminput -find): it may be another one of the same set
    mkdir -p "$d/found"; cp "$src/$n.struct" "$src/$n.clmup" "$src/$n.clmdn" "$d/found/"
    if ( cd "$d/found"; "$new" afminput "$n" -find > afminput.log 2>&1 ); then
      echo "   operation found by WienX [$(sed -n 2,4p "$d/found/afminput.log" | tr -s ' ' | paste -sd';')]: $(cmp -s "$d/found/$n.inclmcopy_st" "$d/wienx/$n.inclmcopy_st" && echo "the same rules" || echo "other rules"); on the densities: $(densities "$d/found" "$n")"
    else
      echo "   NO operation found by WienX: $(tail -1 "$d/found/afminput.log" | cut -c1-200)"
    fi
  fi
  if [ -n "$golden" ]; then
    local g=$here/golden/afminput; mkdir -p "$g"
    cp "$d/wienx/$n.struct" "$g/$name.struct"; cp "$d/wienx/$n.inclmcopy_st" "$g/$name.inclmcopy"
    tail -5 "$d/wienx/$n.inclmcopy_st" | head -3 > "$g/$name.op"
    awk '/ATOM *NUMBER/ {if (line) print line; line=""} /CLM\(R\) FOR L/ {line = line " " substr($0,16,3) " " substr($0,24,2)} END {print line}' "$d/wienx/$n.clmup" > "$g/$name.lm"
  fi
}
prepared() { # NAME MOMENTS : wienx init of validation/reference/magnetism/NAME.struct in WORKDIR/init_NAME/NAME
  local d=$w/init_$1/$1; rm -rf "$w/init_$1"; mkdir -p "$d"; cp "$here/reference/magnetism/$1.struct" "$d/"
  ( cd "$d"; "$new" init "$1" -sp -moments "$2" -numk 50 > init.log 2>&1 ) || { echo "$1: wienx init failed: $(tail -1 "$d/init.log")"; exit 2; }
}
# the densities that come with the Cr and NiO test cases are not a pair that one operation connects (they differ
# by 1e-6 and 1e-4 of their largest value under any rules), so the densities are not looked at there
golden=; shipped=1
compare cr_af cr_af "$tests/cr_af" "0.5,0.5,0.5\n" -shift 0.5,0.5,0.5
[ "$2" = -golden ] && golden=1; shipped=
compare cuoaf cuoaf "$tests/cuoaf" "0.5,0,0.5\n" -shift 0.5,0,0.5
golden=; shipped=1
compare nio_afm nio_afm "$tests/nio_afm" " 1 0 0 0.5\n 0 1 0 0.5\n 0 0 1 0.5\n" -op "1 0 0 0.5; 0 1 0 0.5; 0 0 1 0.5"
shipped=
prepared cr_afm ud
compare cr_afm cr_afm "$w/init_cr_afm/cr_afm" " 1 0 0 0.5\n 0 1 0 0.5\n 0 0 1 0.5\n" -shift 0.5,0.5,0.5
[ "$2" = -golden ] && golden=1
prepared rutile_afm udnn
compare rutile_afm rutile_afm "$w/init_rutile_afm/rutile_afm" " 0 -1 0 0.5\n 1 0 0 0.5\n 0 0 1 0.5\n" -op "0 -1 0 0.5; 1 0 0 0.5; 0 0 1 0.5"
prepared fef2_afm udnn
compare fef2_afm fef2_afm "$w/init_fef2_afm/fef2_afm" " 0 -1 0 0.5\n 1 0 0 0.0\n 0 0 1 0.5\n" -op "0 -1 0 0.5; 1 0 0 0; 0 0 1 0.5"
prepared mnte_afm udn
compare mnte_afm mnte_afm "$w/init_mnte_afm/mnte_afm" " -1 0 0 0\n 0 -1 0 0\n 0 0 1 0.5\n" -op "-1 0 0 0; 0 -1 0 0; 0 0 1 0.5"
