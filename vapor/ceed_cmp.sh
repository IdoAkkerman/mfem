#!/bin/bash
# Run one case on the CPU path and on the libCEED path (both without a
# preconditioner) and compare the Newton histories, the statistics and the
# final solutions (ceed_cmp.py).
#   ./ceed_cmp.sh NAME NP DEVICE <vapor options>
# e.g. ./ceed_cmp.sh b2 2 ceed-cpu -p bubbles -n 100 -We 400 -dt 1e-2 -ms 10
# VAPOR: binary of the libCEED run (default ./vapor); VAPOR_CPU: binary of
# the CPU run (default: the same). Output in runs-ceed/NAME_{cpu,ceed}.*
NAME=$1; NP=$2; DEV=$3; shift 3
DIR=$(cd $(dirname $0) && pwd)
VAPOR=${VAPOR:-$DIR/vapor}
VAPOR_CPU=${VAPOR_CPU:-$VAPOR}
mkdir -p runs-ceed && cd runs-ceed
mpirun -np $NP $VAPOR_CPU "$@" -pc 0 -pl 1 -out ${NAME}_cpu \
   -save ${NAME}_cpu.vec > ${NAME}_cpu.log 2>&1
mpirun -np $NP $VAPOR "$@" -dev $DEV -ceed -pc 0 -pl 1 -out ${NAME}_ceed \
   -ref ${NAME}_cpu.vec > ${NAME}_ceed.log 2>&1
python3 -I $DIR/ceed_cmp.py $NAME
