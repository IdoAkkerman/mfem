#!/bin/bash
# Lid-driven cavity, Re = 100 (rho = 1, mu = 0.01, unit lid velocity), run
# to the steady state (t = 20, backward Euler, dt = 0.05) on 16x16 (r4) and
# 32x32 (r5) elements of the unit square:
#  - rbvms-hdiv, pressure order 1 and 2 (velocity one order higher in its own
#    direction), strong normal and weak (Nitsche) tangential velocity;
#  - rbvms (miniapps/fluids/rbvms, H1 NURBS velocity and pressure of equal
#    order), weak velocity on the whole boundary (h1w-*), order 1 on
#    square-nurbs.mesh and order 2 on square-nurbs-o2.mesh (the miniapp takes
#    its NURBS space from the mesh, -o does not elevate it);
#  - rbvms with strong velocity on the whole boundary (h1s-*), for reference.
# All runs are serial so that ldc_sample can read the VisIt output. Runs whose
# sample.log exists are skipped.
# Usage: run_ldc.sh <build dir> <run dir>
B=${1:-/hdd/ido/fork/tudship-wt/rbvms-hdiv-ceed-build}
R=${2:-$B/runs/ldc}
H=$(dirname $(readlink -f $0))
D=$H/../../data
mkdir -p $R && cd $R
TIME="-s 21 -dt 0.05 -tf 20"
SAMPLE="$B/rbvms-hdiv/ldc_sample -vd solution -c 1 -n 129 -o centerlines.dat"
case_run() # name command...
{
   local name=$1; shift
   [ -f $name/sample.log ] && return
   mkdir -p $name && (cd $name && "$@" > log 2>&1 && $SAMPLE > sample.log 2>&1)
}
H1="$B/miniapps/fluids/rbvms/rbvms -p 2 $TIME --dt_vis 20 -ri -1 -lt 1e-3 -li 250"
for r in 4 5; do
   case_run hdiv-o1-r$r mpirun -np 1 $B/rbvms-hdiv/rbvms-hdiv \
      -m $D/square-nurbs.mesh -p 1 -wbc 1 -o 1 -r $r $TIME -dtv 20 &
   case_run hdiv-o2-r$r mpirun -np 1 $B/rbvms-hdiv/rbvms-hdiv \
      -m $D/square-nurbs.mesh -p 1 -wbc 1 -o 2 -r $r $TIME -dtv 20 &
   case_run h1w-o1-r$r $H1 -m $D/square-nurbs.mesh -wbc 1 -r $r &
   case_run h1w-o2-r$r $H1 -m $H/square-nurbs-o2.mesh -wbc 1 -r $r &
   case_run h1s-o1-r$r $H1 -m $D/square-nurbs.mesh -sbc 1 -r $r &
   case_run h1s-o2-r$r $H1 -m $H/square-nurbs-o2.mesh -sbc 1 -r $r &
done
wait
for r in 4 5; do
   for d in hdiv-o1 hdiv-o2 h1w-o1 h1w-o2 h1s-o1 h1s-o2; do
      echo "$d-r$r: $(cat $d-r$r/sample.log)"
   done
done
