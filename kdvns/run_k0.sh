#!/bin/bash
# K0: Section 4.2, Figs. 3-5, mesh invariance. h from (42): h = 0.5 max sqrt(A).
# The paper does not give the initial condition; we use the two-bubble IC (45)
# of K2 (see the report). "fixed": Ca, Re of the 256^2 mesh on every mesh;
# "scaled": Ca = h, Re = 2/Ca of each mesh. On 256^2 both coincide.
source "$(dirname "$0")/run_common.sh"
for N in ${MESHES:-64 128}; do
   run k0 k0_fixed_$N -ic 2 -n $N -hf 0.5 -hN 256 -tf ${TF:-100} -spd 4 -no-pv
   run k0 k0_scaled_$N -ic 2 -n $N -hf 0.5 -tf ${TF:-100} -spd 4 -no-pv
done
N=256
run k0 k0_256 -ic 2 -n $N -hf 0.5 -tf ${TF:-100} -spd 4 -no-pv
