#!/bin/bash
# Run one case on the CPU path and on the libCEED path (both without a
# preconditioner, -pc 0, same options) and compare the Newton logs and the
# statistics with ceed_cmp.py.
#   ceed_cmp.sh NAME NP DEV <kdvns options...>
# e.g. ceed_cmp.sh k1_16 4 ceed-cpu -ic 1 -n 16 -ms 30
# Environment: KD_CPU, KD_CEED (binaries; default: kdvns next to this
# script), NP_CPU (ranks of the CPU run, default NP), OUT (output dir,
# default runs-ceed).
HERE=$(cd "$(dirname "$0")" && pwd)
KD_CPU=${KD_CPU:-$HERE/kdvns}
KD_CEED=${KD_CEED:-$HERE/kdvns}
OUT=${OUT:-runs-ceed}
name=$1 np=$2 dev=$3; shift 3
NP_CPU=${NP_CPU:-$np}
mkdir -p "$OUT"
c="$OUT/${name}_cpu" g="$OUT/${name}_ceed"
echo "mpirun -np $NP_CPU $KD_CPU $* -pc 0 -pl 1 -no-pv -spd 0 -out $c" > "$c.cmd"
mpirun -np $NP_CPU $KD_CPU "$@" -pc 0 -pl 1 -no-pv -spd 0 -out "$c" > "$c.log" 2>&1
echo "mpirun -np $np $KD_CEED $* -pc 0 -pl 1 -no-pv -spd 0 -dev $dev -ceed -out $g" > "$g.cmd"
mpirun -np $np $KD_CEED "$@" -pc 0 -pl 1 -no-pv -spd 0 -dev "$dev" -ceed -out "$g" > "$g.log" 2>&1
python3 "$HERE/ceed_cmp.py" "$c" "$g" | tee "$OUT/${name}_cmp.txt"
