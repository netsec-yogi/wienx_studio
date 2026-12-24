#!/bin/bash
# Regenerate validation/golden/*.txt from the original routines. usage: make_golden.sh [WIEN2K_SRC]
set -e
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "${1:-$here/../../wien2k-src}" && pwd); tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
cd "$tmp"; F="-ffree-form -ffree-line-length-none -O2 -w -I$src/SRC_lapw1"
gfortran $F -cpp -c "$src/SRC_lapw1/W2kinit.F" -o init.o
gfortran $F -c "$here/fortran/golden_math.f90" -o main.o
i=0; for f in SRC_lapw1/{ylm,sphbes,dvbes1,outwinb}.f SRC_Globals/{gaunt,t3j,t3j0,ph,charge}.f; do i=$((i+1)); gfortran $F -c "$src/$f" -o o$i.o; done
gcc -c "$src/SRC_lapw1/W2kutils.c" -w -o utils.o
gfortran *.o -o golden && ./golden && mv *.txt "$here/golden/"
