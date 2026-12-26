#!/bin/sh
# Keep assertions enabled.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
: "${CXX:=c++}"
: "${CXXFLAGS:=-O3 -std=c++17}"
for t in orbits triangular diagonals validate exact
do
    "$CXX" $CXXFLAGS ${OPENMP:-} "$t.cpp" -o "$tmp/$t"
done
"$tmp/orbits" >"$tmp/reps"
"$tmp/validate" <"$tmp/reps"
"$tmp/exact" <"$tmp/reps"
if [ "${1:-}" = quick ]; then
    "$tmp/triangular" 0 42 <"$tmp/reps" | sort -n >"$tmp/test"
    awk '$1<42 && $1!=0 && $1!=2 && $1!=3 && $1!=14 && $1!=15' counts.txt >"$tmp/ref"
    cmp "$tmp/test" "$tmp/ref"
    echo "Quick checks passed. These checks cover 37 triangular orbits."
    exit 0
fi
"$tmp/triangular" <"$tmp/reps" >"$tmp/raw"
"$tmp/diagonals" 0 <"$tmp/reps" >>"$tmp/raw"
"$tmp/diagonals" 1 <"$tmp/reps" >>"$tmp/raw"
sort -n "$tmp/raw" >"$tmp/computed"
cmp counts.txt "$tmp/computed"
awk 'NF!=6 || $1!=NR-1 || $2%156 || $6!=($1==0?169:0) {bad=1}
     {w+=$2; total+=$2*$6}
     END{if(bad || NR!=10026 || w!=3071563*156 || total!=26364)exit 1
         print NR,"orbits,",total,"finite order matrices, all Clifford."}' "$tmp/computed"
