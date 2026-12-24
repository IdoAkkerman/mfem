#!/bin/bash
# CPU path vs libCEED path of cahn-hilliard: same options, no preconditioner,
# Newton history printed (-pl 1). Writes NAME_cpu.log / NAME_ceed.log and the
# statistics files; compare them with ceed_cmp.py NAME_cpu NAME_ceed.
# usage: [BIN=path/to/cahn-hilliard] ceed_cmp.sh NAME NP DEVICE <driver options>
#   e.g. ceed_cmp.sh a16 4 ceed-cpu -n 16 -a 300 -ms 30
#        ceed_cmp.sh g16 1 ceed-cuda:/gpu/cuda/gen -n 16 -a 300 -ms 30
name=$1; np=$2; dev=$3; shift 3
BIN=${BIN:-./cahn-hilliard}
mpirun -np $np $BIN "$@" -pc 0 -pl 1 -no-pv -spd 0 -out ${name}_cpu > ${name}_cpu.log 2>&1
mpirun -np $np $BIN "$@" -pc 0 -pl 1 -no-pv -spd 0 -out ${name}_ceed -dev $dev -ceed > ${name}_ceed.log 2>&1
