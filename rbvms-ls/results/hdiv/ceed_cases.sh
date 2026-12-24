#!/bin/bash
# CPU path against libCEED path of rbvms-ls-hdiv: Newton histories.
# Usage: ceed_cases.sh <tag> <binary> <np> [driver options, e.g. -d ceed-cpu -ceed -cc]
# Small meshes, unpreconditioned FGMRES without restart (-pc 0 -kd 3000).
R=/hdd/ido/fork/tudship-wt/rbvms-ls-hdiv-ceed-build/runs
D=/hdd/ido/fork/tudship-wt/rbvms-ls-hdiv-ceed/data
export TMPDIR=$R/tmp
tag=$1; exe=$2; np=$3; shift 3
EXTRA=("$@")
run() { # name args
   name=$1; shift
   d=$R/$tag/$name; rm -rf $d; mkdir -p $d; cd $d
   if [ $np -gt 1 ]; then mpirun -np $np $exe "$@" "${EXTRA[@]}" > log.txt 2>&1
   else $exe "$@" "${EXTRA[@]}" > log.txt 2>&1; fi
   echo "$name rc=$?"
}
S="-pc 0 -lt 1e-8 -li 3000 -kd 3000"
SQ="-m $D/square-nurbs.mesh"
DAM="-l $R/dambreak.so --slip-bdr 1 -s 45 -dt 0.01 -tf 0.03 -dtv 0.01 -nsk0 1"
LDC="-l $R/ldc.so --weak-bdr 1 -rho0 1 -rho1 1 -mu0 0.01 -mu1 0.01 -dt 0.05 -tf 0.15 -dtv 0.05"
MMS="-l $R/mms.so --weak-bdr 1 -rho0 1e-3 -rho1 1e-3 -mu0 1 -mu1 1 -dt 1 -tf 3 -dtv 1"
run dam-o1 $SQ -r 2 -o 1 $DAM $S
run dam-o1-exact $SQ -r 2 -o 1 $DAM $S -jac 1
run dam-o2 $SQ -r 1 -o 2 $DAM $S
run ldc-o1 $SQ -r 2 -o 1 $LDC $S
run ldc-o2 $SQ -r 1 -o 2 $LDC $S
run mms-o2 $SQ -r 2 -o 2 $MMS $S
