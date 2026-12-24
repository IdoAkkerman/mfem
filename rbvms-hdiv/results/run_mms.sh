#!/bin/bash
# Manufactured steady solution (problem 2): convergence on square, curved
# polynomial (-dist 0.15) and rational (pipe-nurbs-2d) NURBS meshes.
# Usage: [ONLY=square|distorted|pipe] run_mms.sh <build dir> <run dir>
# Steady state: 5 backward Euler steps of dt = 10 from the interpolant of the
# exact velocity (the solution does not change after the 5th step, checked
# with 10 steps). Tight Newton/FGMRES tolerances so that the discretization
# error dominates.
B=${1:-/hdd/ido/fork/tudship-wt/rbvms-hdiv-ceed-build}
R=${2:-$B/runs/mms}
D=$(dirname $(readlink -f $0))/../../data
mkdir -p $R && cd $R
EXE=$B/rbvms-hdiv/rbvms-hdiv
COMMON="-p 2 -mu 0.1 -rho 1 -s 21 -dt 10 -tf 50 -nt 1e-10 -nat 1e-12 -lt 1e-10 -li 2000 -ni 20"
run() # name mesh extra order levels...
{
   local name=$1 mesh=$2 extra=$3 o=$4; shift 4
   for r in "$@"; do
      log=$name-o$o-r$r.log
      eval mpirun -np 4 $EXE -m $D/$mesh $extra -o $o -r $r $COMMON \
         -vd $R/vis-$name-o$o-r$r > $log 2>&1
      echo "$name o$o r$r: $(grep 'Final: NE' $log) $(grep 'Final: ||div' $log)"
   done
}
[ -z "$ONLY" -o "$ONLY" = square ] && run square square-nurbs.mesh "-wbc 1" 1 1 2 3 4 5 6
[ -z "$ONLY" -o "$ONLY" = square ] && run square square-nurbs.mesh "-wbc 1" 2 1 2 3 4 5 6
[ -z "$ONLY" -o "$ONLY" = square ] && run square square-nurbs.mesh "-wbc 1" 3 1 2 3 4 5
[ -z "$ONLY" -o "$ONLY" = distorted ] && run distorted square-nurbs.mesh "-wbc 1 -dist 0.15" 2 1 2 3 4 5 6
[ -z "$ONLY" -o "$ONLY" = distorted ] && run distorted square-nurbs.mesh "-wbc 1 -dist 0.15" 3 1 2 3 4 5
[ -z "$ONLY" -o "$ONLY" = pipe ] && run pipe pipe-nurbs-2d.mesh "-wbc '1 2 3 4'" 2 1 2 3 4 5 6
[ -z "$ONLY" -o "$ONLY" = pipe ] && run pipe pipe-nurbs-2d.mesh "-wbc '1 2 3 4'" 3 1 2 3 4 5
