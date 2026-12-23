#!/bin/bash
# S3 (oblique shock, [S] 3.5.2, Fig. 3.5.4: rho along x = 0.9) and
# S4 (shock reflection, [S] 3.5.3, Fig. 3.5.6: rho along y = 0.25), entropy
# variables, LS + DC-Lin / DC-Quad / DC-Mallet (H(9)). Steady, local time
# stepping C_tau = 10, Newton to convergence per pseudo-step.
source "$(dirname "$0")/common.sh"
NP=${NP:-8}
for c in S3 S4; do
   for v in "lin 0" "quad 0" "hm 0" "quad 1" "lin 1"; do
      set -- $v
      run -case $c -dc $1 -dcz $2 -cfl 10 -ts 400 -stol 1e-8 -o ${c}_V_$1_z$2 | grep -E "finish|rror" | head -2
   done
done
python3 - <<'PY'
import numpy as np
b = np.tan(np.radians(29.3)); ys = 0.9*b
np.savetxt("S3_exact.txt", [[0, 1.45843], [ys, 1.45843], [ys, 1.0], [1, 1.0]])
x1 = 0.75/np.tan(np.radians(29.0)); xw = 1/np.tan(np.radians(29.0))
x2 = xw + 0.25/np.tan(np.radians(23.0))
np.savetxt("S4_exact.txt", [[0, 1], [x1, 1], [x1, 1.7], [x2, 1.7], [x2, 2.68728], [4.1, 2.68728]])
PY
P=$HERE/plot_cut.py
python3 $P $RES/S3_rho_x0.9.png rho x=0.9 -- exact S3_exact.txt \
   "DC-Lin" S3_V_lin_z0_nodes.txt "DC-Quad" S3_V_quad_z0_nodes.txt \
   "DC-Mallet" S3_V_hm_z0_nodes.txt "DC-Quad (z1, Shakib)" S3_V_quad_z1_nodes.txt
python3 $P $RES/S4_rho_y0.25.png rho y=0.25 -- exact S4_exact.txt \
   "DC-Lin" S4_V_lin_z0_nodes.txt "DC-Quad" S4_V_quad_z0_nodes.txt \
   "DC-Mallet" S4_V_hm_z0_nodes.txt "DC-Quad (z1, Shakib)" S4_V_quad_z1_nodes.txt
