#!/bin/bash
# K1: Section 5.1, three bubbles (44), 256^2, Ca = 1/256, Re = 512.
source "$(dirname "$0")/run_common.sh"
N=${N:-256}
run k1 k1_$N -ic 1 -n $N -tf ${TF:-100} -spd 8
