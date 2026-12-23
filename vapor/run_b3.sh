#!/bin/bash
# B3: evaporation and condensation of a single bubble, Section 5.1 (Tables
# 3-5, Figs. 11-13). Unit square, no-slip walls, theta = theta_bc on the walls.
# Usage: run_b3.sh full|reduced [theta_bc ...]
#  full:    the paper's case: 512^2, dt = 1e-3, T = 200 (2e5 steps; far
#           beyond this job's budget, see the report)
#  reduced: 128^2 with We/16 (the interface is resolved as on 512^2 with the
#           paper's We: width ~ We^{-1/2}); dt = 0.02 instead of 1e-3 (0.05: 750 GMRES its per Newton it,
#           ~4 min per step);
#           stops after WALL seconds; GMRES rel. tol. 1e-4 (1e-10 hit the
#           1000-iteration cap and Newton failed at the first steps)
NP=${NP:-6}
WALL=${WALL:-7200}
MODE=${1:-reduced}; shift
THETAS=${@:-0.80 0.90}
VAPOR=${VAPOR:-$(cd $(dirname $0) && pwd)/vapor}
mkdir -p runs/b3 && cd runs/b3
for th in $THETAS; do
  if [ $MODE = full ]; then
    mpirun -np $NP $VAPOR -p evap$th -sdt 10 -out b3_full_th$th > b3_full_th$th.log 2>&1 &
  else
    mpirun -np $NP $VAPOR -p evap$th -n 128 -We 32893.75 -dt 0.02 -tf 200 -lt 1e-4 \
      -sdt 1 -wall $WALL -out b3_red_th$th > b3_red_th$th.log 2>&1 &
  fi
done
wait
