#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
python3 -B verify.py
python3 -B walk.py
python3 -B fifth.py
python3 -B divisor.py
