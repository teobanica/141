#!/bin/sh
set -eu
cd "$(dirname "$0")"
base=$(pwd)
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for x in graphs cubic quartic
do
    nvcc -O3 -arch="${CUDA_ARCH:-sm_86}" -std=c++17 "$x.cu" -o "$tmp/$x"
    (cd "$tmp"; "./$x" > "$x.out")
    diff -u "$x.txt" "$tmp/$x.out"
    if [ "$x" = graphs ];then python3 -B verify.py "$tmp/graphs.dat"; fi
done
(cd "$tmp"; ./cubic 64 && ./quartic 64) > "$tmp/first"
diff -u sample.txt "$tmp/first"
echo "Full CUDA tables and prefix agreed."
