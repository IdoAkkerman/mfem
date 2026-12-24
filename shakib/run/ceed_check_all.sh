#!/bin/bash
# -check-ceed (libCEED vs CPU residual and Jacobian action) over cases x
# variable sets x constraint rows:  DEV=ceed-cpu NP=2 BIN=<build>/shakib/shakib ceed_check_all.sh
B=${BIN:-../shakib}
dev=${DEV:-ceed-cpu}
np=${NP:-2}
for c in ${CASES:-S2 S3 S4 S6 S5 S7 H1 H1b}; do
 for v in ${SETS:-V U rho p}; do
  for cr in 1 0; do
   extra="-dc quad -dcz 0"
   case $c in S5|S7) extra="-dc quad -dcz 0 -cfl 10";; S6) extra="-dc quad -dcz 0 -dt 0.05";; H1|H1b) extra="-dc min -dcz 0";; esac
   log=check_${c}_${v}_crows${cr}_np${np}.log
   mpirun -np $np $B -case $c -vars $v -crows $cr -d $dev -check-ceed $extra > $log 2>&1
   r=$(grep -E 'check-ceed (PASSED|FAILED)' $log)
   m=$(grep 'check-ceed dt' $log | grep -v 'k = 0' | awk '{gsub(",","",$7); gsub(",","",$12); if ($7+0>a) a=$7+0; if ($12+0>b) b=$12+0} END{printf "res %.1e jac %.1e", a, b}')
   z=$(grep 'check-ceed dt' $log | grep 'k = 0' | awk '{gsub(",","",$10); gsub(",","",$15); if ($10+0>a) a=$10+0; if ($15+0>b) b=$15+0} END{printf "(k=0: res %.1e jac %.1e)", a, b}')
   echo "$c $v crows=$cr np=$np $dev: $m $z ${r:-ERROR $(grep -i -m1 'error\|abort\|verif' $log)}"
  done
 done
done
