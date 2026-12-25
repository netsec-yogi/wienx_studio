#!/bin/sh
# Builds the reference sgroup of WIEN2k 24.1 without optimisation.
#
# The sources read past the end of three-element arrays (sgroup.c:96, 673, 986, math_sg.c:225);
# gcc 13 with optimisation turns that into a program that stops on every cubic structure
# ("Error lat==CUBIC in det_pgrp()"). Without optimisation the program does what its authors meant.
#
# usage: build_sgroup_reference.sh        writes .reference/sgroup_O0/sgroup
set -e
here=$(cd "$(dirname "$0")" && pwd)
src="$here/../../wien2k-src/SRC_sgroup"
out="$here/../.reference/sgroup_O0"
mkdir -p "$out/src"
cp "$src"/*.c "$src"/*.h "$out/src/"
gcc -O0 -w -o "$out/sgroup" "$out"/src/*.c -lm
echo "$out/sgroup"
