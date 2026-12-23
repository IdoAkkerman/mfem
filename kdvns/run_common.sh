#!/bin/bash
# Common settings of the kdvns run scripts. Run from the build directory's
# runs/ folder, e.g.  cd <build>/runs && ../kdvns/run_k1.sh
# Environment overrides: NP (ranks, default 16), WALL (seconds, default 7200),
# TF (final time), EXTRA (extra options).
KD=${KD:-$(cd "$(dirname "$0")" && pwd)/kdvns}
NP=${NP:-16}
WALL=${WALL:-7200}
EXTRA=${EXTRA:-}
run() {   # run <case dir> <name> <options...>
   local dir=$1 name=$2; shift 2
   mkdir -p "$dir"
   echo "mpirun -np $NP $KD $* -wall $WALL -out $dir/$name $EXTRA" > "$dir/$name.cmd"
   mpirun -np $NP $KD "$@" -wall $WALL -out "$dir/$name" $EXTRA > "$dir/$name.log" 2>&1
   tail -8 "$dir/$name.log"
}
