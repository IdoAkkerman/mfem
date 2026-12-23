#!/bin/bash
# CH1, Section 4.1.1(a), Figs. 2-9 and 16: alpha = 3000, cbar = 0.63.
# Quadratic C1 on 32^2, 64^2, 128^2 with the same initial condition, generated
# on 32^2 and transferred by knot insertion; quartic C3 on 64^2 (Fig. 7 right,
# 9) with its own initial condition (spaces not nested); 64^2 with 4 Gauss
# points per direction (Remark 6).
source "$(dirname "$0")/run_common.sh"
P="-a 3000 -cb 0.63 -seed 1 -nc 32"
run ch1/ch1_32  4 -n 32  $P -ms 3000
run ch1/ch1_64  8 -n 64  $P
run ch1/ch1_128 16 -n 128 $P
run ch1/ch1_64_nq4 8 -n 64 $P -nq 4 -no-pv
run ch1/ch1_64_p4 16 -n 64 -o 4 -a 3000 -cb 0.63 -seed 2 -nc 64
# Remark 8: smaller perturbations (L = 5e-4: similar dynamics; L = 5e-5: the
# paper found no phase separation)
run ch1/ch1_64_L5e-4 8 -n 64 $P -L 5e-4 -spd 2
run ch1/ch1_64_L5e-5 8 -n 64 $P -L 5e-5 -spd 2
