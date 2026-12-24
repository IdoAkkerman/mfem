#!/bin/bash
# CPU path vs libCEED path of the volume integrator, same options, GMRES
# without a preconditioner on both sides (-pc -1). Run in an empty directory:
#   DEV=ceed-cpu NP=2 ceed_cmp.sh <name> <shakib options...>
# Results: cpu/<name>*, ceed/<name>*, summary line from ceed_cmp.py.
BIN=${BIN:-$(dirname "$0")/../../../repro-shakib-ceed-build/shakib/shakib}
DEV=${DEV:-ceed-cpu}
NP=${NP:-2}
CPUDEV=${CPUDEV:-cpu}
name=$1; shift
mkdir -p cpu ceed
LIN="-pc -1 -lrt ${LRT:-1e-10} -lit 3000 -kdim 300 -npl 1 -vs -1"
(cd cpu && mpirun -np $NP $BIN "$@" $LIN -d $CPUDEV -o $name > $name.log 2>&1)
(cd ceed && mpirun -np $NP $BIN "$@" $LIN -d $DEV -ceed -o $name > $name.log 2>&1)
python3 $(dirname "$0")/ceed_cmp.py cpu ceed $name
