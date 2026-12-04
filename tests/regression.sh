#!/bin/sh
set -eu
binary=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
fixtures=$(cd "$(dirname "$0")/../fixtures" && pwd)
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
cd "$scratch"
cp "$fixtures/top800CellcycleGenes.pcl" input.pcl
"$binary" -h >help.txt
grep -q 'Usage:' help.txt
reject() {
    if "$binary" "$@" >stdout.txt 2>stderr.txt; then
        printf 'Unexpected success: %s\n' "$*" >&2
        exit 1
    fi
    test -s stderr.txt
}
reject
reject -f input.pcl -k 801
printf 'ID\tNAME\tGWEIGHT\tExp\nEWEIGHT\t\t\t1\t2\nG\t\t1\t2\n' >bad.pcl
reject -f bad.pcl
printf 'ID\tNAME\tGWEIGHT\tExp\nEWEIGHT\t\t\t1\nG\t\t1\t2' >single.pcl
"$binary" -f single.pcl >stdout.txt
test "$(wc -l <single.cdt)" -eq 2
cp single.pcl collision.cdt
reject -f collision.cdt
cmp single.pcl collision.cdt
printf 'ID\tNAME\tGWEIGHT\tExp\r\nEWEIGHT\t\t\t1\r\nG1\t\t1\t2\r\nG2\t\t1\t2\r\n' >identical.pcl
"$binary" -f identical.pcl -p 0 >stdout.txt
awk -F '\t' 'NF != 4 || $4 != "1.000000" {exit 1} END {if (NR != 1) exit 1}' identical.gtr
"$binary" -f input.pcl --simd off >stdout.txt
cmp "$fixtures/top800CellcycleGenes.cdt" input.cdt
awk -F '\t' '
    NR == FNR { node[FNR]=$1 FS $2 FS $3; score[FNR]=$4; count=FNR; next }
    { delta=$4-score[FNR]; if (NF!=4 || $1 FS $2 FS $3!=node[FNR] ||
        $4 !~ /^-?[0-9]+\.[0-9]+$/ || delta>0.000002 || delta< -0.000002) exit 1 }
    END { if (FNR!=count) exit 1 }
' "$fixtures/top800CellcycleGenes.gtr" input.gtr
"$binary" -f input.pcl -u threaded -j 4 --merge-threads 1 --simd off >stdout.txt
cmp input.cdt threaded.cdt
cmp input.gtr threaded.gtr
for workers in 1 4; do
    "$binary" -f input.pcl -u "simd-$workers" -v 1 -j "$workers" --merge-threads 1 >stdout.txt
    cmp input.cdt "simd-$workers.cdt"
    cmp input.gtr "simd-$workers.gtr"
done
"$binary" -f input.pcl -u centered -e 2 -g 2 --simd off >stdout.txt
test "$(wc -l <centered.atr)" -eq 81
"$binary" -f input.pcl -u centered_simd -e 2 -g 2 -v 1 -j 4 >stdout.txt
for extension in cdt gtr atr; do
    cmp "centered.$extension" "centered_simd.$extension"
done
awk 'BEGIN { FS=OFS="\t" } NR==2 { for (i=4; i<=NF; ++i) $i=(i%5)/3 } { print }' input.pcl >weighted.pcl
"$binary" -f weighted.pcl -g 2 --simd off >stdout.txt
"$binary" -f weighted.pcl -g 2 -v 1 -j 4 -u weighted_simd >stdout.txt
cmp weighted.cdt weighted_simd.cdt
cmp weighted.gtr weighted_simd.gtr
"$binary" -f input.pcl -u distance -e 1 -p 0 >stdout.txt
"$binary" -f input.pcl -u kmeans -k 3 -r 0 >stdout.txt
"$binary" -f input.pcl -u som -s 1 -x 2 -y 2 -r 0 >stdout.txt
