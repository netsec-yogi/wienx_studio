#!/bin/bash
# Print a struct file in a form every original program can read, for comparisons:
# ASCII, atom count in columns 28-30, no "Precise positions" block (nn and symmetry ignore it).
sed 's/\r$//' "$1" | iconv -c -t ascii | awk '/^Precise/ {exit}
  NR==2 { k=substr($0,1,4); r=substr($0,5); if (match(r,/[0-9]+/)) { n=substr(r,RSTART,RLENGTH); $0=sprintf("%-4sLATTICE,NONEQUIV.ATOMS:%3d",k,n) } }
  /^ATOM=/ {sub(/=/," ")}
  {print}'
