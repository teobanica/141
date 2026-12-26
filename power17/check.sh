#!/bin/sh
set -eu
cd "$(dirname "$0")"
mode=${1:-quick}
case "$mode" in
    quick|full) ;;
    *) echo "Usage: sh check.sh [quick|full]" >&2; exit 2 ;;
esac
unset PYTHONOPTIMIZE
export LC_ALL=C
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
arch=
case $(uname -m) in
    x86_64|amd64) arch=-march=native ;;
esac
python3 -B formulas.py
"${CXX:-c++}" -O3 -std=c++17 power_check.cpp -o "$tmp/minors"
"$tmp/minors"
if [ "$mode" = full ]; then
    "${CXX:-c++}" -O3 $arch ${OPENMP:-} -std=c++17 power17.cpp -o "$tmp/power"
    "$tmp/power" > "$tmp/counts"
    diff -u power17.txt "$tmp/counts"
    echo 'Power permutation census reproduced.'
fi
