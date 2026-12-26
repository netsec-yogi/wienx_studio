#!/bin/bash
# clmcopy of WienX against the original on the test cases that come with afminput (NiO, CuO, Cr: the density of
# spin down from that of spin up, case.clmup to case.clmdn), and on a small made-up case with a record of lapw2
# (case.scf2up to case.scf2dn, with forces). The original forms its phases in single precision (CMPLX without
# a kind, docs/NUMERICAL_ALGORITHMS.md), so the densities are compared with a build of the original in which
# these two expressions carry the kind 8 and nothing else is changed; the difference from the unchanged
# original is printed as a number.
# usage: compare_clmcopy.sh WORKDIR [-golden]     (-golden: write the small case to validation/golden/clmcopy)
set -e
root=$(cd "$(dirname "$0")/../.." && pwd); w=$(realpath -m "$1"); new=${WIENX_BIN:-$root/wienx/target/release/wienx}
ref=$root/wienx/.reference; tests=$ref/SRC_afminput/afminput_test
[ -x "$ref/SRC_clmcopy/clmcopy" ] || { echo "build the reference first (.reference/build_reference.sh)"; exit 2; }
if [ ! -x "$ref/SRC_clmcopy_double/clmcopy" ]; then
  rm -rf "$ref/SRC_clmcopy_double"; cp -r "$ref/SRC_clmcopy" "$ref/SRC_clmcopy_double"
  ( cd "$ref/SRC_clmcopy_double"; rm -f ./*.o clmcopy
    sed -i 's/tk=cmplx(ct1,st1)/tk=cmplx(ct1,st1,8)/; s/CMPLX(cos(TK),sin(TK))/CMPLX(cos(TK),sin(TK),8)/' clmcopy.f
    [ "$(grep -c ',8)' clmcopy.f)" = 3 ] || { echo "the two expressions of clmcopy.f were not found"; exit 2; }
    make DESTDIR=./ EXECNAM1=struct_afm_check FC=gfortran CC=gcc FGEN= LDFLAGS= LIBS= R_LIBS= \
      FOPT="-ffree-form -O2 -ffree-line-length-none -ffpe-summary=none -fallow-argument-mismatch" > build.log 2>&1 )
fi
original() { # DIR CASE ENDING PROGRAM
  ( cd "$1"; n=$2
    printf "5,'%s.inclmcopy','old','formatted',0\n6,'%s.outputclmcopy','unknown','formatted',0\n7,'%s.dmatup','unknown','formatted',0\n8,'%s.dmatdn','unknown','formatted',0\n20,'%s.struct','old','formatted',0\n21,'%s.scf2up','unknown','formatted',0\n22,'%s.scf2dn','unknown','formatted',0\n17,'%s.%sup','old','formatted',0\n18,'%s.%sdn','unknown','formatted',0\n" "$n" "$n" "$n" "$n" "$n" "$n" "$n" "$n" "$3" "$n" "$3" > clmcopy.def
    "$4" clmcopy.def > clmcopy.log 2>&1 )
}
compare() { # DIR CASE ENDING OPTION
  local d=$1 n=$2 e=$3
  rm -rf "$d/single" "$d/double" "$d/wienx"; mkdir -p "$d/single" "$d/double" "$d/wienx"
  for k in single double wienx; do cp "$d"/in/* "$d/$k/"; done
  original "$d/single" "$n" "$e" "$ref/SRC_clmcopy/clmcopy"; original "$d/double" "$n" "$e" "$ref/SRC_clmcopy_double/clmcopy"
  ( cd "$d/wienx"; "$new" clmcopy "$n" $4 > clmcopy.log 2>&1 ) || { echo "$n: wienx clmcopy failed: $(tail -1 "$d/wienx/clmcopy.log")"; return 1; }
  local density record=
  density=$(cmp -s "$d/double/$n.${e}dn" "$d/wienx/$n.${e}dn" && echo "identical to the original with double-precision phases" || echo "DIFFERENT from the original with double-precision phases")
  [ -e "$d/in/$n.scf2up" ] && record=$(cmp -s "$d/single/$n.scf2dn" "$d/wienx/$n.scf2dn" && echo "; $n.scf2dn identical to the original ($(wc -l < "$d/wienx/$n.scf2dn") lines)" || echo "; $n.scf2dn DIFFERENT")
  echo "$n.${e}dn: $(wc -l < "$d/wienx/$n.${e}dn") lines, $density; $(python3 - "$d/single/$n.${e}dn" "$d/wienx/$n.${e}dn" <<'PY'
import sys
def waves(path):
    text = open(path).read()
    return [complex(float(l[18:37]), float(l[37:56])) for l in text.split("NUMBER OF PW")[1].splitlines()[1:]] if "NUMBER OF PW" in text else []
a, b = waves(sys.argv[1]), waves(sys.argv[2])
same = open(sys.argv[1]).read() == open(sys.argv[2]).read()
print("identical to the unchanged original as well" if same else f"largest difference of a Fourier coefficient from the unchanged original {max((abs(p - q) for p, q in zip(a, b)), default=0):.1e}")
PY
)$record"
}
for n in nio_afm cuoaf cr_af; do
  d=$w/$n; rm -rf "$d"; mkdir -p "$d/in"; cp "$tests/$n/$n.struct" "$tests/$n/$n.clmup" "$d/in/"
  cp "$tests/$n/$n.inclmcopy" "$d/in/$n.inclmcopy" 2>/dev/null || cp "$tests/$n/$n.inclmcopy_st" "$d/in/$n.inclmcopy"
  compare "$d" "$n" clm -sum
done
# a small case: NiO with 9 radial points and the first plane waves, a made-up record with forces; once with
# the rules of the test case (the oxygen atom stays, some of its harmonics change sign) and once with a single
# pair whose harmonics of L = 1 change sign (the forces turn with them)
for n in small pair; do
  d=$w/$n; rm -rf "$d"; mkdir -p "$d/in"
  python3 - "$tests/nio_afm" "$d/in" "$n" <<'PY'
import sys
src, out, name = sys.argv[1:4]
points, waves = 9, 40
struct = open(f"{src}/nio_afm.struct").read().replace("NPT=  381", f"NPT=  {points:3}")
open(f"{out}/{name}.struct", "w").write(struct)
lines = open(f"{src}/nio_afm.clmup").read().splitlines()
kept, i = lines[:3], 3
for atom in range(3):
    kept += lines[i:i + 4]; count = int(lines[i + 1][15:18]); i += 4
    for _ in range(count):
        kept += lines[i:i + 2] + lines[i + 2:i + 2 + (points + 3) // 4]
        kept[-1] = kept[-1][:3 + 19 * (points % 4 or 4)]
        i += 2 + (381 + 3) // 4
        kept += lines[i:i + 2]; i += 2
    kept += lines[i:i + 4]; i += 4
kept += lines[i:i + 2] + [f"         {waves:10} NUMBER OF PW"] + lines[i + 3:i + 3 + waves]
open(f"{out}/{name}.clmvalup", "w").write("\n".join(kept) + "\n")
rules = open(f"{src}/nio_afm.inclmcopy").read()
if name == "pair":
    rules = """   1                                              NUMBER of ATOMS to CHANGE
   1   2                                          INTERCHANGE these ATOMS
  1.00000000000  0.00000000000  0.00000000000    1    0    0 0.00000000     SYMMETRY OPERATION
  0.00000000000  1.00000000000  0.00000000000    0    1    0 0.00000000
  0.00000000000  0.00000000000  1.00000000000    0    0    1 0.00000000
   3                                              NUMBER of LM to CHANGE SIGN
  1 0    1 0 -1.00
 -1 1   -1 1 -1.00
  4 0    4 3  0.50
   1   0   0   0.50000
   0   1   0   0.50000
   0   0   1   0.50000
"""
open(f"{out}/{name}.inclmcopy", "w").write(rules)
def atom(n, charge):
    return f""":POS{n:03}: ATOM   -{n} X,Y,Z = 0.{n}0000 0.{n}0000 0.{n}0000  MULT= 1  ZZ= 28.000  Atom{n}

       LMMAX  5
       LM=   0 0  2 0  4 0  4 3  6 0

:CHA{n:03}: TOTAL VALENCE CHARGE INSIDE SPHERE {n:3} =   {charge:.4f}    (RMT=  2.3000 )
:PCS{n:03}: PARTIAL CHARGES SPHERE ={n:3} S,P,D,F,      D-EG,D-T2G 
:QTL{n:03}: {charge / 4:.4f} 3.1322 2.3158 0.0088 0.0000 0.0000 0.0000 0.6721 1.6437 0.0000 0.0000 0.0000
        Q-s-low E-s-low   Q-p-low E-p-low   Q-d-low E-d-low   Q-f-low E-f-low
:EPL{n:03}:  0.9973 -4.5381    2.9696 -2.4318    0.0009 -2.4932    0.000{n} -2.5142
        Q-s-hi  E-s-hi    Q-p-hi  E-p-hi    Q-d-hi  E-d-hi    Q-f-hi  E-f-hi 
:EPH{n:03}:  0.1527  0.4376    0.1626  0.5922    2.3149  0.6100    0.008{n}  0.6277
"""
record = """:GAP (global)   :    0.0    Ry =     0.0   eV (metal)
:BAN00009:   9    0.211176    0.577549  1.00000000
        Energy to separate low and high energystates:    0.16118

:NOE  : NUMBER OF ELECTRONS          =   36.000

:FER  : F E R M I - ENERGY(TETRAH.M.)=   0.7527029347
:GMA  : POTENTIAL AND CHARGE CUT-OFF  16.00 Ry**.5

""" + "\n".join(atom(n, c) for n, c in ((1, 9.6087), (2, 8.7960), (3, 4.1234))) + """
:CHA  : TOTAL VALENCE CHARGE INSIDE UNIT CELL =      18.000000

:SUM  : SUM OF EIGENVALUES =         -19.931915065

       VALENCE-FORCE IN mRy/a.u. = |F|    Fx             Fy             Fz
:FVA001:   1.ATOM      1.250000000000      0.500000000000     -0.750000000000      0.875000000000
:FVA002:   2.ATOM      2.250000000000      1.500000000000     -1.750000000000      1.875000000000
:FVA003:   3.ATOM      3.250000000000      2.500000000000     -2.750000000000      2.875000000000
a line after the forces
:FSU001:   1.ATOM      4.250000000000      0.500000000000     -0.750000000000      0.125000000000
:FSU002:   2.ATOM      5.250000000000      1.500000000000     -1.750000000000      1.125000000000
:FSU003:   3.ATOM      6.250000000000      2.500000000000     -2.750000000000      2.125000000000
"""
open(f"{out}/{name}.scf2up", "w").write(record)
PY
  compare "$d" "$n" clmval ""
  if [ "$2" = -golden ]; then
    g=$root/wienx/validation/golden/clmcopy; mkdir -p "$g"
    cp "$d"/in/* "$g/"; cp "$d/double/$n.clmvaldn" "$g/$n.clmvaldn"; cp "$d/single/$n.scf2dn" "$g/$n.scf2dn"
    echo "$n: written to validation/golden/clmcopy"
  fi
done
