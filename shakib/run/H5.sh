#!/bin/bash
# H5: compression corner M = 3, 10 deg, Re = 16800, [H] 5.5, Figs. 17-22.
# Rebuilt 104 x 39 mesh (see cases.hpp), all four variable sets, DC 'min'
# H(11) without the zeroth-order term, local time stepping C_tau = 10,
# Newton per pseudo-step, 1000 steps. Separation/reattachment from the sign
# changes of the consistent C_f.
NP=${NP:-8}
source "$(dirname "$0")/common.sh"
PINF=0.0793624   # R T_inf, R = 0.4*716.5
for v in V U rho p; do
   run -case H5 -vars $v -dc min -dcz 0 -cfl 10 -ts 1000 -stol 1e-8 -pe 25 -o H5_$v | grep -E "retry|finish|stop"
done
python3 $HERE/plot_wall.py $RES/H5_wall.png $PINF --no-classical V H5_V U H5_U \
   "(rho,u,T)" H5_rho "(p,u,T)" H5_p
python3 $HERE/plot_hist.py $RES/H5_residual.png V H5_V_hist.txt U H5_U_hist.txt \
   "(rho,u,T)" H5_rho_hist.txt "(p,u,T)" H5_p_hist.txt
python3 $HERE/sep.py $RES/H5_wall.png.txt > $RES/H5_separation.txt
cat $RES/H5_separation.txt
