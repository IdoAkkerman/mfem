#!/bin/bash
# H4: flat plate M = 3, Re = 1000, [H] 5.4, Figs. 9-14, all four variable
# sets on 112 x 64 (h = 0.0125), DC 'min' H(11) without the zeroth-order
# term, local time stepping CFL 10 (U: 5, and dT/dn = 0 at the exit, -onh 1),
# Newton per pseudo-step.
NP=${NP:-16}
source "$(dirname "$0")/common.sh"
PINF=0.0793624
for v in V rho p; do
   run -case H4 -rs 3 -vars $v -dc min -dcz 0 -cfl 10 -ts 2000 -stol 1e-8 -o H4_$v | grep -E "retry|finish|stop"
done
run -case H4 -rs 3 -vars U -dc min -dcz 0 -cfl 5 -onh 1 -ts 2000 -stol 1e-8 -o H4_U | grep -E "retry|finish|stop"
python3 $HERE/plot_wall.py $RES/H4_wall.png $PINF V H4_V U H4_U "(rho,u,T)" H4_rho "(p,u,T)" H4_p
python3 $HERE/plot_hist.py $RES/H4_residual.png V H4_V_hist.txt U H4_U_hist.txt \
   "(rho,u,T)" H4_rho_hist.txt "(p,u,T)" H4_p_hist.txt
python3 $HERE/sep.py $RES/H4_wall.png.txt > $RES/H4_wall_samples.txt
