#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -I verify.py
d=$(mktemp -d)
trap 'rm -f "$d/demo" && rmdir "$d"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra demo.cpp -o "$d/demo"
"$d/demo"
