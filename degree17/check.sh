#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B verify.py
python3 -B residue.py
"${CXX:-c++}" -O3 -std=c++17 direct.cpp -o "$tmp/direct"
"$tmp/direct" < sample.in > "$tmp/out"
diff -u sample.txt "$tmp/out"
echo "64 graphs compared by scalar replay (including one-sided quartics)."
