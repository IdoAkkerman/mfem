#!/bin/bash
# CPU path unchanged: old binary (CPU job, 4cd073048) vs new binary, default
# solver (ILU), np 4; compares the _hist, _nodes, _wall files byte by byte and
# the logs. Run in an empty directory.
OLD=${OLD:-/hdd/ido/fork/tudship-wt/repro-shakib-build/shakib/shakib}
NEW=${NEW:-/hdd/ido/fork/tudship-wt/repro-shakib-ceed-build/shakib/shakib}
run() { name=$1; shift
  for b in old new; do
    B=$OLD; [ $b = new ] && B=$NEW
    mkdir -p $b; (cd $b && mpirun -np 4 $B "$@" -vs -1 -o $name > $name.log 2>&1)
  done
  s="";
  for f in old/${name}*.txt; do g=new/$(basename $f); cmp -s $f $g && s="$s $(basename $f):same" || s="$s $(basename $f):DIFF"; done
  d=$(diff <(grep -v -i 'time\|Device\|Memory' old/$name.log) <(grep -v -i 'time\|Device\|Memory\|volume integrator' new/$name.log) | wc -l)
  echo "$name:$s log-diff-lines=$d"
}
run S2 -case S2 -dc quad -dcz 0 -cfl 10 -ts 20
run S3 -case S3 -dc hm -dcz 0 -cfl 10 -ts 10
run S4p -case S4 -vars p -dc lin -dcz 0 -cfl 2.5 -ts 5
run H1U0 -case H1 -vars U -dc min -dcz 0 -cfl 10 -ts 20 -crows 0
run H2U -case H2 -vars U -dc hm -dcz 0 -cfl 1 -ts 20
run S5 -case S5 -dc quad -dcz 0 -cfl 10 -cfl0 1 -cflg 1.1 -ts 10
run H4rho -case H4 -vars rho -dc min -dcz 0 -cfl 10 -ts 5
run S6 -case S6 -tau hm -dc none -dt 0.25
run H3paper -case H3 -vars U -dc hm -dcz 0 -cfl 10 -ts 10 -nl paper -lrt 0.1
