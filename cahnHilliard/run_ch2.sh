#!/bin/bash
# CH2, Section 4.1.1(b), Figs. 10-15: alpha = 6000, cbar = 0.63, quadratic C1
# on 64^2, 128^2, 256^2; initial condition generated on 64^2 (the coarsest).
source "$(dirname "$0")/run_common.sh"
P="-a 6000 -cb 0.63 -seed 1 -nc 64"
run ch2/ch2_64  8 -n 64  $P
run ch2/ch2_128 16 -n 128 $P
run ch2/ch2_256 16 -n 256 $P -spd 2
