#!/bin/bash
# CH4 and CH5, Section 4.1.4, Figs. 22-23: mesh-independent model (32),
# lambda = s h^2 (alpha = 1/(3 s h^2)), vs. a fixed lambda = s h_128^2 on all
# meshes. CH4: cbar = 0.63, s = 1; CH5: cbar = 0.50, s = 2.5. Initial
# condition generated on 32^2 and transferred. On 128^2 both choices are the
# same (alpha = 128^2/(3s)), so only one run is made there.
source "$(dirname "$0")/run_common.sh"
for N in 32 64 128; do
   np=$(( N/8 )); (( np < 4 )) && np=4
   run ch4/ch4_fixed_$N $np -n $N -nc 32 -cb 0.63 -seed 1 -s 1 -sN 128 -spd 1
   (( N < 128 )) && \
   run ch4/ch4_scaled_$N $np -n $N -nc 32 -cb 0.63 -seed 1 -s 1 -spd 1
   run ch5/ch5_fixed_$N $np -n $N -nc 32 -cb 0.5 -seed 1 -s 2.5 -sN 128 -spd 1
   (( N < 128 )) && \
   run ch5/ch5_scaled_$N $np -n $N -nc 32 -cb 0.5 -seed 1 -s 2.5 -spd 1
done
