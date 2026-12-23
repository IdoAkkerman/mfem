#!/bin/bash
# K3, K4: Sections 5.3, 5.4 (3D). Paper: 128^3. Default here: N3 = 32
# (reduced for cost, see the report). Full size: N3=128 ../kdvns/run_k34.sh
# For N3 >= 64 the per-element shape cache is switched off (it would need
# ~15 GB at 64^3 and ~120 GB at 128^3).
source "$(dirname "$0")/run_common.sh"
N3=${N3:-32}
CACHE=""
[ "$N3" -ge 64 ] && CACHE="-no-cache"
run k3 k3_$N3 -ic 3 -n $N3 -tf ${TF:-100} -spd 4 $CACHE
run k4 k4_$N3 -ic 4 -n $N3 -tf ${TF:-100} -spd 4 $CACHE
