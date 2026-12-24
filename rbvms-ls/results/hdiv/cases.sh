#!/bin/bash
# G1 identity runs: README cases of rbvms-ls-hdiv, -split, -sharp, shortened.
# Usage: cases.sh <tag> <bin-suffix> <np> [extra options]
#   tag: output directory name; bin-suffix: "-orig" (saved original binaries)
#   or "" (current build); np: MPI ranks (1 = serial run without mpirun)
R=/hdd/ido/fork/tudship-wt/rbvms-ls-hdiv-ceed-build/runs
B=/hdd/ido/fork/tudship-wt/rbvms-ls-hdiv-ceed-build/rbvms-ls
D=/hdd/ido/fork/tudship-wt/rbvms-ls-hdiv-ceed/data
export TMPDIR=$R/tmp
tag=$1; suf=$2; np=$3; shift 3
bin() { if [ -n "$suf" ]; then echo $R/bin/$1$suf; else echo $B/$1; fi; }
run() { # name exe args
   name=$1; exe=$2; shift 2
   d=$R/$tag/$name; rm -rf $d; mkdir -p $d; cd $d
   if [ $np -gt 1 ]; then mpirun -np $np $(bin $exe) "$@" "${EXTRA[@]}" > log.txt 2>&1
   else $(bin $exe) "$@" "${EXTRA[@]}" > log.txt 2>&1; fi
   echo "$name rc=$?"
}
EXTRA=("$@")
M="-m $D/square-nurbs.mesh -r 4 -o 1"
LDC="-l $R/ldc.so --weak-bdr 1 -rho0 1 -rho1 1 -mu0 0.01 -mu1 0.01 -dt 0.05 -tf 0.25 -dtv 0.1"
DAM="-l $R/dambreak.so --slip-bdr 1 -s 45 -dt 0.01 -tf 0.05 -dtv 0.02 -nsk0 1"
MMS="-l $R/mms.so --weak-bdr 1 -rho0 1e-3 -rho1 1e-3 -mu0 1 -mu1 1 -dt 1 -tf 4 -dtv 100"
run hdiv-ldc rbvms-ls-hdiv $M $LDC
run hdiv-dam rbvms-ls-hdiv $M $DAM
run hdiv-mms rbvms-ls-hdiv $M $MMS
run split-dam rbvms-ls-hdiv-split $M $DAM
run split-ldc rbvms-ls-hdiv-split $M $LDC
run sharp-dam rbvms-ls-hdiv-sharp $M -l $R/dambreak.so --slip-bdr 1 -s 45 -dt 0.005 -tf 0.025 -dtv 0.01 -nsk0 1
