#!/bin/sh
# The default is a short test. Use "sh check.sh full" to repeat all CPU searches.
set -eu
cd "$(dirname "$0")"
mode=${1:-quick}
if [ "$#" -gt 1 ]; then echo "Usage: sh check.sh [quick|full]" >&2; exit 2; fi
case "$mode" in
    quick|full) ;;
    *) echo "Usage: sh check.sh [quick|full]" >&2; exit 2 ;;
esac
export LC_ALL=C
unset PYTHONOPTIMIZE
echo "Checking stored totals and small cases directly."
python3 -B audit.py
tmp_affine=$(mktemp -d)
trap 'rm -rf "$tmp_affine"' EXIT
"${CXX:-c++}" -std=c++17 -O3 affine.cpp -o "$tmp_affine/affine"
"$tmp_affine/affine"
for folder in p11 p13 p17 quad17 power17 degree17 flags higher edges
do
    echo "Running $folder ($mode)"
    sh "$folder/check.sh" "$mode"
done
if [ "$mode" = quick ]; then
    echo "Quick CPU checks passed. Use 'sh check.sh full' for the full CPU searches."
else
    echo "CPU checks passed. Run sh quad17/gpu.sh, sh degree17/gpu.sh and sh edges/gpu.sh to regenerate the CUDA searches. Unrestricted p=17 remains open."
fi
