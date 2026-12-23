# B2 (Section 4.2, Table 2): temporal errors at t = 1, 10^4 elements

Command: `vapor/run_b2.sh refs; vapor/run_b2.sh table2run; vapor/run_b2.sh table2` (mpirun -np 4 vapor -p bubbles -dt dt -tf 1 -nt 1e-7 -nat 1e-10 -lt 1e-10).
Reference: Richardson combination (4 X(1e-4) - X(2e-4))/3 instead of the paper's dt = 1e-5 overkill run.
The rows dt = 2e-4 and 1e-4 are the reference runs themselves (their distance to the Richardson reference).

| dt | Y1 ours | Y1 paper | Y2 ours | Y2 paper | Y3 ours | Y3 paper |
|---|---|---|---|---|---|---|
| 0.05 | 3.992e-03 | 8.40e-05 | 6.932e-04 | 2.69e-04 | 3.045e-04 | 2.70e-05 |
| 0.01 | 1.267e-04 | 4.02e-06 | 2.495e-05 | 6.57e-06 | 1.485e-05 | 1.50e-06 |
| 0.005 | 3.054e-05 | 1.02e-06 | 6.285e-06 | 1.64e-06 | 3.722e-06 | 3.83e-07 |
| 0.001 | 1.183e-06 | 4.14e-08 | 2.524e-07 | 6.54e-08 | 1.484e-07 | 1.56e-08 |
| 0.0005 | 2.946e-07 | 1.04e-08 | 6.311e-08 | 1.64e-08 | 3.707e-08 | 3.93e-09 |
| 0.0002 | 4.704e-08 | nan | 1.010e-08 | nan | 5.927e-09 | nan |
| 0.0001 | 1.176e-08 | nan | 2.525e-09 | nan | 1.482e-09 | nan |

Orders (ours):

| dt | Y1 | Y2 | Y3 |
|---|---|---|---|
| 0.01 | 2.14 | 2.07 | 1.88 |
| 0.005 | 2.05 | 1.99 | 2.00 |
| 0.001 | 2.02 | 2.00 | 2.00 |
| 0.0005 | 2.01 | 2.00 | 2.00 |
| 0.0002 | 2.00 | 2.00 | 2.00 |
| 0.0001 | 2.00 | 2.00 | 2.00 |

Ratio ours/paper (dt = 5e-2 ... 5e-4): Y1 47.5, 31.5, 29.9, 28.6, 28.3; Y2 2.6, 3.8, 3.8, 3.9, 3.8;
Y3 11.3, 9.9, 9.7, 9.5, 9.4. The order is 2 as in the paper, but the error constants are larger by a
fixed factor per variable. Not resolved (see the report, Open questions).
