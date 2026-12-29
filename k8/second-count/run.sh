#!/bin/sh
# SPDX-License-Identifier: MIT
# usage: sh run.sh check | full [threads]     (run inside this directory)
#   check  table, compile, tests, the number of flows, a tenth of the sum
#   full   table, compile, tests, the whole sum and the fraction. After a stop,
#          start it again: it goes on after the last finished remainder.
set -e
THREADS=${2:-8}
export PYTHONDONTWRITEBYTECODE=1
ulimit -v 16000000
python3 table.py
g++ -O3 -march=native -std=c++17 -pthread -Wall -Wextra -o count count.cpp
sha256sum table.py table.txt shears.txt count.cpp combine.py test.py
machine() {
  grep -m1 'model name' /proc/cpuinfo
  echo "nproc $(nproc), processors online $(getconf _NPROCESSORS_ONLN), threads used $THREADS"
  echo "no_turbo $(cat /sys/devices/system/cpu/intel_pstate/no_turbo 2>/dev/null || echo unknown)"
  grep -E '^(MemTotal|MemAvailable):' /proc/meminfo
  g++ --version | head -n 1
}
# runs a command and reports its wall time, processor time and largest memory
timed() {
  python3 - "$@" <<'PY'
import resource, subprocess, sys, time
start = time.monotonic()
code = subprocess.run(sys.argv[1:]).returncode
wall = time.monotonic() - start
use = resource.getrusage(resource.RUSAGE_CHILDREN)
print("wall %.2f s, processor %.2f s (user %.2f, system %.2f), largest memory %d kB"
      % (wall, use.ru_utime + use.ru_stime, use.ru_utime, use.ru_stime, use.ru_maxrss))
sys.exit(code)
PY
}
case "$1" in
  check)
    machine
    date
    timed python3 test.py ./count "$THREADS"
    date
    timed ./count -t "$THREADS" -k 6 -m shears.txt --dry table.txt 8
    date
    rm -f tenth.txt
    timed ./count -t "$THREADS" -k 6 -m shears.txt --part 0 10 -o tenth.txt table.txt 8
    date
    ;;
  full)
    machine
    date
    python3 test.py ./count "$THREADS"
    date
    timed ./count -t "$THREADS" -k 6 -m shears.txt -o remainders.txt table.txt 8
    date
    python3 combine.py remainders.txt table.py table.txt shears.txt count.cpp combine.py test.py run.sh > result.txt
    cat result.txt
    ;;
  *)
    echo "usage: sh run.sh check | full" >&2
    exit 2
    ;;
esac
