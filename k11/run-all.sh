#!/bin/bash
# Every command of the section on the first program, in order. Needs Linux, g++ and Python 3.9 or newer.
# MIT License, Copyright (c) 2026 Vin Busquet, see LICENSE in the main folder
#   bash run-all.sh [THREADS]
# Start it in a folder that holds only these files: first_k11_high.cpp first_k11_low.cpp first_k11.py arrangements-k11.txt pattern-k11.txt largest-part.txt run-all.sh
set -eu
T=${1:-6}
for f in first_k11_high first_k11_low low-short.txt low.txt high.txt; do [ ! -e $f ] || { echo "$f is already here, use a new folder"; exit 1; }; done
sum() { echo "$2  $1" | sha256sum -c - || { echo "$1 is not the full output: another SHA-256. A missing line would make the bound too low."; exit 1; }; }
at() { echo; echo "[$SECONDS s] $*"; }

at "build"
g++ -O3 -march=native -std=c++17 -pthread first_k11_high.cpp -o first_k11_high
g++ -O3 -march=native -std=c++17 -pthread first_k11_low.cpp -o first_k11_low

at "check the pattern and the list"
python3 first_k11.py check pattern-k11.txt arrangements-k11.txt

at "ranks 5 to 7, $T threads"
./first_k11_high arrangements-k11.txt $T $(python3 first_k11.py primes 36) 35 38 10 6 460 2000 -1 > high.txt
cat high.txt
[ "$(grep -c '^prime' high.txt)" = 36 ] || { echo "high.txt does not have 36 lines with a prime"; exit 1; }

at "ranks 0 to 4, short, $T threads"
./first_k11_low arrangements-k11.txt $T 2 2 1 > low-short.txt
sum low-short.txt c53bcc5c167f8e57465a50c8a59a06929683931b0643dda1a03e4f13c7f3e7e9
python3 first_k11.py value pattern-k11.txt arrangements-k11.txt high.txt low-short.txt 2 2 1 largest-part.txt

at "ranks 0 to 4, long, $T threads"
./first_k11_low arrangements-k11.txt $T 8 5 2 > low.txt
sum low.txt 5094f61e4c86aa205ccb2397ac9cc805f69a365cb8e9b10a02d9ff6bc680b906

at "the value"
python3 first_k11.py value pattern-k11.txt arrangements-k11.txt high.txt low.txt 8 5 2 largest-part.txt
at "done"
