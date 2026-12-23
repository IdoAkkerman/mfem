#!/bin/bash
# H2 (1D shock, [H] 5.2, Fig. 4) and H3 (oblique shock, [H] 5.3, Figs. 6-7)
# in all four variable sets, DC = nu_HM (H(9), inviscid runs), no zeroth
# order DC term ([H](5)). H2: 100 steps at C_tau = 1; H3: C_tau = 10, full
# Newton (fields) and paper mode (1 Newton iteration per step, GMRES tol 0.1)
# for the residual histories.
source "$(dirname "$0")/common.sh"
for v in V U rho p; do
   run -case H2 -vars $v -dc hm -dcz 0 -cfl 1 -ts 100 -stol 1e-12 -o H2_$v | grep finish
   NP=8 run -case H3 -vars $v -dc hm -dcz 0 -cfl 10 -ts 150 -stol 1e-12 -o H3_$v | grep finish
   NP=8 run -case H3 -vars $v -dc hm -dcz 0 -cfl 10 -ts 150 -stol 1e-12 -nl paper -nlp 1 -lrt 0.1 -o H3p_$v | grep finish
done
python3 $HERE/plot_cut.py $RES/H2_rho.png rho y=-0.1 -- V H2_V_nodes.txt U H2_U_nodes.txt "(rho,u,T)" H2_rho_nodes.txt "(p,u,T)" H2_p_nodes.txt
python3 $HERE/plot_cut.py $RES/H3_rho_x0.9.png rho x=0.9 -- exact $RES/S3_exact.txt V H3_V_nodes.txt U H3_U_nodes.txt "(rho,u,T)" H3_rho_nodes.txt "(p,u,T)" H3_p_nodes.txt
python3 $HERE/plot_hist.py $RES/H3_residual_paper.png V H3p_V_hist.txt U H3p_U_hist.txt "(rho,u,T)" H3p_rho_hist.txt "(p,u,T)" H3p_p_hist.txt
