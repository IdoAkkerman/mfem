#!/bin/bash
# CH8, Remark 9: the CH1 problem (alpha = 3000, cbar = 0.63) on (0,2)^2.
# Same element size as CH1 on 64^2 (h = 1/64): 128^2 elements; the initial
# condition is generated on 64^2 (same control-point density as CH1's 32^2).
source "$(dirname "$0")/run_common.sh"
run ch8/ch8_128 16 -n 128 -nc 64 -dl 2 -a 3000 -cb 0.63 -seed 1
