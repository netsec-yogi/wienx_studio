#!/bin/bash
# Compare `wien2k nn` with the original nn on every distinct struct file of the source tree.
# usage: compare_nn.sh [EXTRA_STRUCT_DIR]     outputnn and nnshells must match except for spacing at line ends
root=$(cd "$(dirname "$0")/../.." && pwd); export root; tmp=${KEEP:-$(mktemp -d)}; export tmp; [ -n "$KEEP" ] || trap 'rm -rf "$tmp"' EXIT
cargo build -q --release --manifest-path "$root/wien2k-rs/Cargo.toml" || exit 1
one() { W=$root/wien2k-rs/target/release/wien2k; n=$(md5sum < "$1" | cut -c1-6)-$(basename "$1" .struct); mkdir -p $tmp/$n/{orig,rust}; cd $tmp/$n
  "$root/wien2k-rs/validation/clean_struct.sh" "$1" > orig/c.struct; cp orig/c.struct rust; cd orig; t0=$(date +%s%N)
  printf "66,'c.outputnn','unknown','formatted',0\n67,'c.nnshells','unknown','formatted',0\n88,'c.bva','unknown','formatted',0\n20,'c.struct','old','formatted',0\n21,'c.struct_nn','unknown','formatted',0\n" > nn.def
  echo 2 | timeout 55 "$root/wien2k-ref/wienroot/nn" nn.def > log 2>&1; a=$?; t1=$(date +%s%N); cd ../rust; timeout 40 $W nn c > log 2>&1; b=$?; cd ..; echo "$(((t1-t0)/1000000)) $((($(date +%s%N)-t1)/1000000))" > time_ms
  [ $a = 124 ] && { echo "timeout $n: original did not finish"; return; }
  if [ $b = 2 ]; then echo "refused $n (original exit $a): $(head -c 120 rust/log)"; return; fi
  for f in outputnn nnshells; do for k in orig rust; do sed 's/ *$//' $k/c.$f > $k.$f; done; done
  bad=; tail -n +3 orig.outputnn > a; tail -n +3 rust.outputnn > b; cmp -s a b || bad="outputnn"
  cmp -s orig.nnshells rust.nnshells || bad="$bad nnshells"
  if [ -e rust/c.struct_nn ]; then t=" regrouped"
    # the original writes RELA without its label, so the mode line is not compared
    $W struct format orig/c.struct_nn | sed '1,3d' > a; sed 1,3d rust/c.struct_nn | sed '/^Precise/,$d' > b; cmp -s a b || bad="$bad struct_nn"
  elif grep -q 'created a new' orig/log; then bad="$bad regroup-missing"; fi
  [ -z "$bad" ] && echo "same $n$t" || { echo "DIFF $n: $bad"; for f in $bad; do diff orig.$f rust.$f 2>/dev/null| head -${LINES_SHOWN:-6} | cut -c1-150; done; }; }
export -f one
find "$root/wien2k-src" $1 -name '*.struct' -print0 | xargs -0 md5sum | sort | uniq -w32 | cut -c35- | tr '\n' '\0' | xargs -0 ls -S | xargs -d '\n' -P 14 -I{} bash -c 'one "{}"' | tee /dev/stderr 2>$tmp/all | grep -v ^same; echo "same: $(grep -c ^same $tmp/all), regrouped: $(grep -c regrouped $tmp/all), refused: $(grep -c ^refused $tmp/all), timeout: $(grep -c ^timeout $tmp/all), different: $(grep -c ^DIFF $tmp/all)"
