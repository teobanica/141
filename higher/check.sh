#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
python3 -B count.py
python3 -B probe.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -B lift.py > "$tmp/lift.txt"
diff -u lift.txt "$tmp/lift.txt"
cat "$tmp/lift.txt"
