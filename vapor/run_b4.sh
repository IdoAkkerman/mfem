#!/bin/bash
# B4: vapor bubble in a temperature gradient, 2D, Section 5.2.1 (Fig. 14).
# Unit square, no-slip walls, theta = 0.85 at y = 0 and 0.87 at y = 1.
# Usage: run_b4.sh full|reduced
#  full:    the paper's case: 1024^2, dt = 5e-4, T = 500 (1e6 steps; far
#           beyond this job's budget, see the report)
#  reduced: 128^2 with We/64 (interface resolved as on 1024^2 with the
#           paper's We: width ~ We^{-1/2}); dt = 0.02, GMRES rel. tol. 1e-4;
#           stops after WALL seconds
NP=${NP:-4}
WALL=${WALL:-7200}
MODE=${1:-reduced}
VAPOR=${VAPOR:-$(cd $(dirname $0) && pwd)/vapor}
mkdir -p runs/b4 && cd runs/b4
if [ $MODE = full ]; then
  mpirun -np $NP $VAPOR -p tgrad -sdt 10 -out b4_full > b4_full.log 2>&1
else
  mpirun -np $NP $VAPOR -p tgrad -n 128 -We 51203.125 -dt 0.02 -tf 500 -lt 1e-4 \
    -sdt 1 -wall $WALL -out b4_red > b4_red.log 2>&1
fi
