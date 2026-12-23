#!/bin/bash
# S7: compression corner M = 3, 10 deg, Re = 16800, [S] 6.1, Figs. 6.1.3-6.1.4,
# Table 6.1.1. Mesh (a) 104 x 39 rebuilt (domain from x = -0.2), entropy
# variables, LS + DC-Quad (Q2) without the zeroth-order term, C_tau = 10.
# Mesh (b) (4095 elements, dy_min 3.25e-4) is not rebuilt (topology unknown).
NP=${NP:-8}
source "$(dirname "$0")/common.sh"
PINF=0.0793624
run -case S7 -dc quad -dcz 0 -cfl 10 -ts 1000 -stol 1e-8 -pe 25 -vs 0 -o S7 | grep -E "retry|finish|stop"
python3 $HERE/plot_wall.py $RES/S7_wall.png $PINF --no-classical "S7 (104x39)" S7
python3 $HERE/sep.py $RES/S7_wall.png.txt > $RES/S7_separation.txt
cat $RES/S7_separation.txt
