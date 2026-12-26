#!/bin/sh
set -eu
cd "$(dirname "$0")"
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
python3 -B residue.py
"${CXX:-c++}" -std=c++17 -O3 finish.cpp -o "$temp/finish"
"$temp/finish" < reps.txt > "$temp/cpu"
diff -u expected.txt "$temp/cpu"
cat "$temp/cpu"
