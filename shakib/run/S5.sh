#!/bin/bash
# S5: flat plate (Carter), M = 3, Re = 1000 ([S] 4.3.1, 5.2, 5.3.2), entropy
# variables, LS + DC-Quad (without the zeroth-order term, see REPORT), steady
# with local time stepping C_tau = 10 and Newton per pseudo-step.
# Meshes 28x16 ... 224x128 (h = 0.05 ... 0.00625); Fig. 5.2.1 run with the
# viscous outflow terms dropped (-onv 1); LS-only run on 112x64.
source "$(dirname "$0")/common.sh"
NP=${NP:-16}
for r in 1 2 3 4; do
   run -case S5 -rs $r -dc quad -dcz 0 -cfl 10 -cfl0 1 -cflg 1.1 -ts 2000 -stol 1e-8 -o S5_r$r | grep -E "finish|stop"
done
run -case S5 -rs 3 -dc quad -dcz 0 -cfl 10 -cfl0 1 -cflg 1.1 -ts 2000 -stol 1e-8 -onv 1 -o S5_r3_onv | grep -E "finish|stop"
run -case S5 -rs 3 -dc none -cfl 10 -cfl0 1 -cflg 1.1 -ts 2000 -stol 1e-8 -o S5_r3_ls | grep -E "finish|stop"
python3 $HERE/plot_wall.py $RES/S5_wall.png 0.07936 "h=0.05" S5_r1 "h=0.025" S5_r2 \
   "h=0.0125" S5_r3 "h=0.00625" S5_r4
python3 $HERE/plot_wall.py $RES/S5_fig521.png 0.07936 "viscous outflow terms kept" S5_r3 \
   "viscous outflow terms dropped" S5_r3_onv
