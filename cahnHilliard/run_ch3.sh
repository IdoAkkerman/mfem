#!/bin/bash
# CH3, Section 4.1.2, Figs. 17-21: alpha = 3000, cbar = 0.50, 128^2.
source "$(dirname "$0")/run_common.sh"
run ch3/ch3_128 16 -n 128 -a 3000 -cb 0.5 -seed 1 -nc 128 -spd 8
