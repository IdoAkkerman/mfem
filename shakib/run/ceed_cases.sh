#!/bin/bash
# CPU path vs libCEED path on short runs of every case type, GMRES without a
# preconditioner on both sides, Newton to 1e-10 (so that the converged steps
# agree to round-off). Steady cases that start from a uniform state ramp C_tau
# from 1 (-cfl0 1 -cflg 1.5): at C_tau = 10 the CPU run itself does not
# converge Newton in the first pseudo-step, and the paths then drift apart
# (see the report: the DC tangent at a uniform state). Run in an empty dir:
#   DEV=ceed-cpu NP=2 ceed_cases.sh                                   (/cpu/self)
#   DEV=ceed-cuda:/gpu/cuda/gen NP=1 BIN=<cuda build>/shakib/shakib ceed_cases.sh
# CASES="S2 H1U0 ..." selects cases.
S=$(cd "$(dirname "$0")" && pwd)/ceed_cmp.sh
N="-nrt 1e-10 -nat 1e-14 -nit 15"
R="-cfl0 1 -cflg 1.5"
c() { name=$1
  if [ -n "$CASES" ] && ! [[ " $CASES " == *" $name "* ]]; then return; fi
  $S "$@" $N | tee -a summary.txt; }
c S2 -case S2 -dc quad -dcz 0 -cfl 10 -ts 20
c S3V -case S3 -dc quad -dcz 0 -cfl 10 $R -ts 15
c S3p -case S3 -vars p -dc hm -dcz 0 -cfl 10 $R -ts 15
c S4rho -case S4 -vars rho -dc lin -dcz 0 -cfl 2.5 $R -ts 8
c H1U0 -case H1 -vars U -dc min -dcz 0 -cfl 10 -ts 20 -crows 0
c H1bp -case H1b -vars p -dc min -dcz 0 -cfl 10 -ts 20
c H2U -case H2 -vars U -dc hm -dcz 0 -cfl 1 -ts 20
c S5V -case S5 -dc quad -dcz 0 -cfl 10 $R -ts 15
c H4U -case H4 -vars U -dc min -dcz 0 -cfl 5 $R -onh 1 -ts 10
c S6gls -case S6 -tau hm -dc none -dt 0.25
c S6gal -case S6 -tau none -dc none -dt 0.25
c H3Upaper -case H3 -vars U -dc hm -dcz 0 -cfl 10 -ts 10 -nl paper
c H3Upaper_nodc -case H3 -vars U -dc none -cfl 10 -ts 10 -nl paper
c H5V -case H5 -dc min -dcz 0 -cfl 10 $R -ts 5
