#!/bin/bash
# K2: Section 5.2, coalescence of two bubbles (45), 256^2.
source "$(dirname "$0")/run_common.sh"
N=${N:-256}
run k2 k2_$N -ic 2 -n $N -tf ${TF:-100} -spd 8
