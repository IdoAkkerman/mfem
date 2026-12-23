#!/bin/bash
# S6a: 1D acoustic wave, constant-in-time slabs ([S] 4.3.2, Table 4.3.1 bottom
# rows), Galerkin (tau = 0) and GLS (tau with (2/dt)^2), converged Newton.
# IC with p = rho0 c0^2 (1/gamma + S) (decision Q6). Error = |V^h - V|_A0/|V|_A0
# at T = lambda/c0 (also the rho error normalized by the perturbation).
source "$(dirname "$0")/common.sh"
: > S6a_table.txt
for tau in none hm; do
   for C in 100 50 25 12.5 6.25 2.5 1; do
      dt=$(python3 -c "print($C*0.01)")
      r=$(run -case S6 -tau $tau -dc none -dt $dt -o S6a_${tau}_C$C | grep -E "normalized|relative" | awk '{print $NF}' | tr '\n' ' ')
      echo "$tau $C $dt $r" >> S6a_table.txt
   done
done
cp S6a_table.txt $RES/
python3 - <<'PY'
import numpy as np
for tau in ["none", "hm"]:
    d = np.array([l.split()[1:] for l in open("S6a_table.txt") if l.startswith(tau)], float)
    C, e = d[:, 0], d[:, 3]
    o = np.log(e[:-1] / e[1:]) / np.log(C[:-1] / C[1:])
    print(tau, "orders between consecutive C_dt:", " ".join("%.2f" % v for v in o))
PY
