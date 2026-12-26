#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B interior.py
"${CXX:-c++}" -O3 -std=c++17 ../p13/orbits.cpp -o "$tmp/orbits"
"$tmp/orbits" > "$tmp/reps" 2> "$tmp/counts"
python3 -B check.py "$tmp/reps" ../p13/counts.txt
python3 -B bounds.py
