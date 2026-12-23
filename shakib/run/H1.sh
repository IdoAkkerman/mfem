#!/bin/bash
# H1: Poiseuille, [H] 5.1, Figs. 2-3, all four variable sets, DC 'min' H(11)
# without the zeroth-order term. Reconstructed data (Q7, see REPORT):
# H1 = Re 1e4 on the channel width 2 (mu = 2e-4), H1b = mu 4e-4 (the paper's
# "theoretical" pressure 71.0008/71.0000). Steady residual stalls at ~1e-10
# (round-off at M = 0.1), so 500 pseudo-steps. Both treatments of the
# constrained nodes (-crows 1 default, -crows 0 = S^T R) since p is
# prescribed at the exit, where they differ.
NP=1
source "$(dirname "$0")/common.sh"
for CR in 1 0; do
T=$RES/H1_table_crows$CR.txt
echo "# case set p_max p_min  ([H] Fig. 3: V 71.0281/70.9890, U 71.0005/70.9883, rho 71.0136/71.0000, p 71.0007/71.0000; exact 71.0008/71.0000)" > $T
for c in H1 H1b; do for v in V U rho p; do
   run -case $c -vars $v -dc min -dcz 0 -cfl 10 -ts 500 -stol 1e-10 -crows $CR -o ${c}_$v | grep -E "finish|stop"
   awk -v c=$c -v v=$v '!/^#/{if(min==""||$7<min)min=$7; if($7>max)max=$7} END{printf "%s %s %.5f %.5f\n",c,v,max,min}' ${c}_${v}_nodes.txt >> $T
done; done
cat $T
done
