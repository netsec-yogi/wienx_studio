#!/bin/bash
# Does the ORIGINAL nn/symmetry give the same results for files rewritten by the Rust code?
# usage: check_struct_interop.sh   (needs ../wienx/.reference/wienroot and ../wien2k-src)
root=$(cd "$(dirname "$0")/../.." && pwd); export root; tmp=$(mktemp -d); export tmp; trap 'rm -rf "$tmp"' EXIT
cargo build -q --manifest-path "$root/wienx/Cargo.toml" || exit 1
one() { n=$(basename "$1" .struct); for k in orig rust; do d=$tmp/$n/$k; mkdir -p $d; cd $d
    if [ $k = orig ]; then cat "$1" > c.struct; else "$root/wienx/target/debug/wienx" struct format "$1" > c.struct || { echo "FAIL $n: rust"; return; }; fi
    printf "66,'c.outputnn','unknown','formatted',0\n67,'c.nnshells','unknown','formatted',0\n88,'c.bva','unknown','formatted',0\n20,'c.struct','old','formatted',0\n21,'c.struct_nn','unknown','formatted',0\n" > nn.def
    printf "66,'c.outputs','unknown','formatted',0\n17,'c.in2_sy','unknown','formatted',0\n20,'c.struct','old','formatted',0\n21,'c.struct_st','unknown','formatted',0\n" > symmetry.def
    echo 2 | timeout 40 "$root/wienx/.reference/wienroot/nn" nn.def > nn.log 2>&1; echo "nn $?" > status
    timeout 40 "$root/wienx/.reference/wienroot/symmetry" symmetry.def > symmetry.log 2>&1; echo "symmetry $?" >> status; done
  cd $tmp/$n; bad=
  for f in status c.nnshells c.outputs c.in2_sy; do cmp -s orig/$f rust/$f || bad="$bad $f"; done
  # skip the header, which echoes the lattice text; compare struct_st by content, not spacing
  diff -qbB <(tail -n +5 orig/c.outputnn) <(tail -n +5 rust/c.outputnn) > /dev/null || bad="$bad c.outputnn"
  for k in orig rust; do "$root/wienx/target/debug/wienx" struct format $k/c.struct_st > $k.st || bad="$bad unreadable-$k"; done
  cmp -s orig.st rust.st || bad="$bad c.struct_st"
  [ -z "$bad" ] && echo "same $n ($(tr '\n' ' ' < orig/status))" || { echo "DIFF $n:$bad"; for f in $bad; do diff -b orig/$f rust/$f | head -4 | cut -c1-110; done; }; }
export -f one
ls "$root"/wien2k-src/example_struct_files/*.struct | xargs -P 12 -I{} bash -c 'one {}'
