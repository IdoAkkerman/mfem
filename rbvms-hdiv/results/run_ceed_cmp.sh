#!/bin/bash
# libCEED against CPU for rbvms-hdiv, small meshes, short runs (correctness
# only), no preconditioner (-pc 0):
#  1. -cc: before every step the libCEED residual and Jacobian action are
#     compared with the CPU evaluation (relative differences printed);
#  2. Newton histories of the CPU run (CPU build) and the libCEED run, with
#     tight linear solves so that the histories do not depend on the Krylov
#     round-off: newton_cmp.py prints the largest relative difference of the
#     printed (4 digit) Newton residual norms above 1e-12.
# Usage: run_ceed_cmp.sh <cpu build> <ceed build> <run dir> <device> [np list]
#   e.g. run_ceed_cmp.sh $B $B $B/runs/ceed ceed-cpu "1 2"
#        run_ceed_cmp.sh $B $BC $BC/runs/ceed ceed-cuda:/gpu/cuda/gen 1
B=${1:-/hdd/ido/fork/tudship-wt/rbvms-hdiv-ceed-build}
BC=${2:-$B}
R=${3:-$BC/runs/ceed}
DEV=${4:-ceed-cpu}
NPS=${5:-1 2}
H=$(dirname $(readlink -f $0))
D=$H/../../data
mkdir -p $R && cd $R
T="-dt 0.1 -tf 0.3 -pc 0 -lt 1e-12 -li 2000 -nt 1e-10 -nat 1e-13"
TAG=$(echo $DEV | tr ':/' '__')
cmp_run() # name args...
{
   local name=$1; shift
   for np in $NPS; do
      local lc=$name-np$np-cpu.log lg=$name-np$np-$TAG.log
      [ -f $lc ] || mpirun -np $np $B/rbvms-hdiv/rbvms-hdiv "$@" $T -vd vis \
         > $lc 2>&1
      mpirun -np $np $BC/rbvms-hdiv/rbvms-hdiv "$@" $T -vd vis -d $DEV -ceed \
         -cc > $lg 2>&1
      local rc=$?
      echo "$name np$np $DEV: rc $rc," \
           "$(python3 $H/newton_cmp.py $lc $lg)"
   done
}
cmp_run sq-o1 -m $D/square-nurbs.mesh -p 1 -wbc 1 -o 1 -r 2
cmp_run sq-o2 -m $D/square-nurbs.mesh -p 1 -wbc 1 -o 2 -r 2
cmp_run sq-o2-nohess -m $D/square-nurbs.mesh -p 1 -wbc 1 -o 2 -r 2 -no-hess
cmp_run dist-o2-form1 -m $D/square-nurbs.mesh -p 1 -wbc 1 -o 2 -r 2 \
   -dist 0.15 -form 1
cmp_run pipe-o2 -m $D/pipe-nurbs-2d.mesh -p 2 -wbc "1 2 3 4" -o 2 -r 1
cmp_run mms-o3 -m $D/square-nurbs.mesh -p 2 -wbc 1 -o 3 -r 1
cmp_run cube-o1-nohess -m $D/cube-nurbs.mesh -p 1 -wbc 1 -o 1 -r 1 -no-hess
