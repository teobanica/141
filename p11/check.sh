#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
unset PYTHONOPTIMIZE
for test in newton3_hist periods; do
    python3 -B "$test.py" > "$work/$test.txt"
    diff -u "$test.txt" "$work/$test.txt"
    echo "$test passed"
done
if [ "${1:-}" = quick ]; then exit 0; fi
"${CXX:-c++}" -std=c++17 -O3 newton3.cpp -o "$work/census"
"$work/census" > "$work/newton3.txt"
diff -u newton3.txt "$work/newton3.txt"
echo "Census passed at 5, 7 and 11."
