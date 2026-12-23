#!/bin/bash
# B2: coalescence of two vapor bubbles, Section 4.2 (Figs. 7-9, Table 2).
# 10^4 quadratic C^1 periodic elements, Re = 400, We = 1.6e5, kappa = 1.
# Usage: run_b2.sh entropy|refs|table2run|table2|all
#  entropy: T = 10 with dt = 1e-2, 5e-3, 2e-3 (Fig. 9a; the paper's
#           dt = 1e-5 to T = 10 (1e6 steps) is not run, see the report)
#  refs:    reference solutions at t = 1 with dt = 2e-4 and 1e-4 (the paper
#           uses one overkill run with dt = 1e-5); Richardson combination in
#           b2_post.py
#  table2run: dt = 5e-2, 1e-2, 5e-3, 1e-3, 5e-4 to t = 1, saved
#  table2:  L2 differences to the reference (after refs and table2run)
# All Table 2 runs use NP2 ranks (the saved vectors are per rank).
WHAT=${1:-all}
NP2=${NP2:-4}
VAPOR=${VAPOR:-$(cd $(dirname $0) && pwd)/vapor}
mkdir -p runs/b2 && cd runs/b2
SOLV="-nt 1e-7 -nat 1e-10 -lt 1e-10"
if [ $WHAT = entropy -o $WHAT = all ]; then
  for c in "1e-2 2" "5e-3 2" "2e-3 4"; do
    set -- $c
    mpirun -np $2 $VAPOR -p bubbles -dt $1 -tf 10 $SOLV -sdt 0.1 \
      -out b2_T10_dt$1 > b2_T10_dt$1.log 2>&1 &
  done
  wait
fi
if [ $WHAT = refs -o $WHAT = all ]; then
  for dt in 2e-4 1e-4; do
    mpirun -np $NP2 $VAPOR -p bubbles -dt $dt -tf 1 $SOLV -save b2_t1_dt$dt.vec \
      -out b2_t1_dt$dt > b2_t1_dt$dt.log 2>&1 &
  done
  wait
fi
if [ $WHAT = table2run -o $WHAT = all ]; then
  for dt in 5e-2 1e-2 5e-3 1e-3 5e-4; do
    mpirun -np $NP2 $VAPOR -p bubbles -dt $dt -tf 1 $SOLV -save b2_t1_dt$dt.vec \
      -out b2_t1_dt$dt > b2_t1_dt$dt.log 2>&1
  done
fi
if [ $WHAT = table2 -o $WHAT = all ]; then
  # Richardson reference (4 X_{1e-4} - X_{2e-4})/3; the distance of the two
  # reference runs to it estimates the reference error
  python3 -I $(dirname $VAPOR)/b2_post.py richardson $NP2
  for dt in 5e-2 1e-2 5e-3 1e-3 5e-4 2e-4 1e-4; do
    mpirun -np $NP2 $VAPOR -p bubbles -load b2_t1_dt$dt.vec -tf 0 \
      -ref b2_t1_ref.vec -dt $dt -out b2_cmp_dt$dt > b2_cmp_dt$dt.log 2>&1
  done
  python3 -I $(dirname $VAPOR)/b2_post.py table2
fi
