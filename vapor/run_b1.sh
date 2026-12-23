#!/bin/bash
# B1: manufactured solution, Section 4.1 / Table 1. Delta x = 1e-3 (1000
# elements), p = 2 and 3, Delta t = 0.1 ... 1e-3, errors at t = 0.5.
# Usage: run_b1.sh [np]   (run in the build directory's vapor/ or set VAPOR)
NP=${1:-4}
VAPOR=${VAPOR:-$(cd $(dirname $0) && pwd)/vapor}
mkdir -p runs/b1 && cd runs/b1
for p in 2 3; do
  rm -f b1_p${p}_errors.dat
  for dt in 1e-1 5e-2 1e-2 5e-3 1e-3; do
    mpirun -np $NP $VAPOR -p mms -n 1000 -o $p -dt $dt -tf 0.5 \
      -nt 1e-9 -nat 1e-11 -lt 1e-13 -out b1_p${p}_dt${dt} > b1_p${p}_dt${dt}.log 2>&1
    cat b1_p${p}_dt${dt}_errors.dat >> b1_p${p}_errors.dat
    grep "MMS errors\|Newton:" b1_p${p}_dt${dt}.log
  done
done
