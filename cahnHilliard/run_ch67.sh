#!/bin/bash
# CH6 (Section 4.2.1, Figs. 24-27: alpha = 200, cbar = 0.63) and CH7
# (Section 4.2.2, Figs. 28-31: alpha = 600, cbar = 0.75) in 3D.
# The paper uses 128^3. Default here: a reduced mesh N3 (see the report);
# N3=128 gives the paper's case (about 2.1M unknowns; far beyond 2 h on
# 16 cores).
source "$(dirname "$0")/run_common.sh"
N3=${N3:-32}
run ch6/ch6_$N3 16 -d 3 -n $N3 -nc $N3 -a 200 -cb 0.63 -seed 1 -spd 2
run ch7/ch7_$N3 16 -d 3 -n $N3 -nc $N3 -a 600 -cb 0.75 -seed 1 -spd 2
