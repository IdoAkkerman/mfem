#!/bin/bash
# S2: 1D steady shock M = 2 ([S] 3.5.1, Figs. 3.5.1-3.5.2), entropy variables.
# LS, DC-Lin, DC-Quad, DC-Mallet(H(9)); DC with (dcz 1, Shakib) and without
# (dcz 0) the zeroth-order term. Steady tolerance 1e-5 (the printed shock
# data satisfy Rankine-Hugoniot to ~6 digits only, see REPORT).
source "$(dirname "$0")/common.sh"
for v in "none 0 10" "quad 1 10" "quad 0 10" "lin 0 10" "hm 0 10"; do
   set -- $v
   run -case S2 -dc $1 -dcz $2 -cfl $3 -ts 300 -stol 1e-5 -o S2_V_$1_z$2 | grep finish
done
# DC-Lin with the zeroth-order term: Newton diverges at C_tau = 10, 3, 1;
# paper mode (1 pass) does not converge either (see REPORT)
run -case S2 -dc lin -dcz 1 -cfl 1 -ts 300 -stol 1e-5 -nl paper -o S2_V_lin_z1 | grep -E "step   300|finish"
P=$HERE/plot_cut.py
python3 $P $RES/S2_rho.png rho y=-0.5 -6,6 -- LS S2_V_none_z0_nodes.txt \
   "DC-Lin (z0)" S2_V_lin_z0_nodes.txt "DC-Quad (z0)" S2_V_quad_z0_nodes.txt \
   "DC-Quad (z1, Shakib)" S2_V_quad_z1_nodes.txt "DC-HM" S2_V_hm_z0_nodes.txt
