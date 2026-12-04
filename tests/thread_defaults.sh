#!/bin/sh
set -eu
binary=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
fixtures=$(cd "$(dirname "$0")/../fixtures" && pwd)
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cd "$scratch"
cp "$fixtures/top800CellcycleGenes.pcl" input.pcl

run() {
    stem=$1
    shift
    "$binary" -f input.pcl -u "$stem" "$@" >stdout.txt 2>"$stem.log"
}

run explicit --merge-simd on --merge-threads 2 -j 2 --simd on
if grep -q 'initial SIMD on, merge SIMD on' explicit.log; then
    simd=on
else
    grep -q 'initial SIMD off, merge SIMD off' explicit.log
    simd=off
fi
run inherited --threads 2
grep -q "initial threads 2, merge threads 2, initial SIMD $simd, merge SIMD $simd" inherited.log
grep -Eq 'merge profile G: [1-9][0-9]* parallel pairs' inherited.log
cmp explicit.cdt inherited.cdt
cmp explicit.gtr inherited.gtr

run default
grep -q "initial threads 1, merge threads 1, initial SIMD $simd, merge SIMD off" default.log
run override --merge-threads 1 --threads 2
grep -q "initial threads 2, merge threads 1, initial SIMD $simd, merge SIMD off" override.log
grep -q 'merge profile G: 0 parallel pairs in 0 rounds' override.log
run scalar -j 2 -v 0
grep -q 'initial threads 2, merge threads 2, initial SIMD off, merge SIMD off' scalar.log
run merge_auto --merge-simd auto --threads 2 --simd off
grep -q "initial threads 2, merge threads 2, initial SIMD off, merge SIMD $simd" merge_auto.log
