#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
g++ -std=c++17 -O3 cubes.cpp -o cubes
./cubes >actual.txt
cmp actual.txt cubes.txt
python3 classify.py
python3 geometry.py
python3 bounds.py
g++ -std=c++17 -O3 pairs.cpp -o pairs
./pairs
echo PASS
