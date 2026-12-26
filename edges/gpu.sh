#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for k in select replay fifth
do
    nvcc -O3 -std=c++17 -arch="${CUDA_ARCH:-sm_86}" "$k.cu" -o "$tmp/$k"
    (cd "$tmp"; "./$k" > "$k.out")
done
python3 -B verify.py "$tmp"
