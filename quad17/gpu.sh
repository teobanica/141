#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"${NVCC:-nvcc}" -O3 -arch="${CUDA_ARCH:-sm_86}" -std=c++17 separable.cu -o "$tmp/quad"
"$tmp/quad" > "$tmp/new"
cmp reps.txt "$tmp/new"
echo "CUDA list reproduced, including coverage and ordering."
sh check.sh full
