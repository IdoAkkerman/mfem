Default linear tolerance (-lt 1e-8). Entry: max |Newton norm diff| / max Newton norm of the run (4 printed digits) / FGMRES iteration counts / max field diff / max field (6 printed digits).

| case | /cpu/self np1 | /cpu/self np2 | /gpu/cuda/ref np1 | /gpu/cuda/shared np1 | CPU np1 vs CPU np2 (reference) |
|---|---|---|---|---|---|
| dam-o1 | 0.0e+00 / same its / 0.0e+00 | 0.0e+00 / same its / 0.0e+00 | 0.0e+00 / same its / 0.0e+00 | 0.0e+00 / same its / 0.0e+00 | 0.0e+00 / same its / nan |
| dam-o1-exact | 5.4e-17 / same its / 0.0e+00 | 3.3e-17 / same its / 0.0e+00 | 4.4e-17 / same its / 0.0e+00 | 4.4e-17 / same its / 0.0e+00 | 4.4e-17 / same its / nan |
| dam-o2 | 2.1e-17 / same its / 0.0e+00 | 6.2e-16 / same its / 0.0e+00 | 6.2e-16 / same its / 0.0e+00 | 6.2e-16 / same its / 0.0e+00 | 9.0e-18 / same its / nan |
| ldc-o1 | 1.3e-09 / same its / 0.0e+00 | 1.3e-09 / same its / 0.0e+00 | 1.9e-09 / same its / 0.0e+00 | 1.9e-09 / same its / 0.0e+00 | 1.9e-11 / same its / nan |
| ldc-o2 | 2.4e-10 / same its / 0.0e+00 | 5.2e-10 / same its / 0.0e+00 | 2.8e-12 / its differ / 0.0e+00 | 2.8e-12 / its differ / 0.0e+00 | 5.3e-10 / same its / nan |
| mms-o2 | 1.6e-09 / its differ / 4.2e-06 | 5.8e-10 / its differ / 8.4e-06 | 4.5e-10 / its differ / 4.2e-06 | 4.5e-10 / its differ / 4.2e-06 | 9.9e-07 / its differ / nan |

Tight linear tolerance (-lt 1e-12).

| case | /cpu/self np1 | /cpu/self np2 | /gpu/cuda/ref np1 | /gpu/cuda/ref np2 | CPU np1 vs CPU np2 (reference) |
|---|---|---|---|---|---|
| dam-o2 | 3.8e-14 / same its / 0.0e+00 | 2.5e-14 / same its / 1.1e-06 | 4.3e-14 / same its / 0.0e+00 | 2.7e-14 / same its / 1.1e-06 | 4.7e-14 / same its / nan |
| ldc-o1 | 8.0e-16 / same its / 0.0e+00 | 3.8e-15 / its differ / 0.0e+00 | 3.1e-16 / same its / 0.0e+00 | 7.0e-15 / its differ / 0.0e+00 | 5.5e-15 / its differ / nan |
| ldc-o2 | 2.4e-13 / same its / 0.0e+00 | 2.9e-15 / same its / 0.0e+00 | 1.6e-13 / same its / 0.0e+00 | 1.4e-14 / same its / 0.0e+00 | 7.7e-13 / its differ / nan |
| mms-o2 | 8.6e-14 / same its / 0.0e+00 | 9.7e-14 / its differ / 0.0e+00 | 1.0e-13 / its differ / 0.0e+00 | 1.2e-13 / its differ / 0.0e+00 | 9.9e-07 / its differ / nan |

-cc (libCEED vs CPU copy, every step): max relative difference
  ceedcpu-np1      residual 1.2e-15, Jacobian action 6.7e-16 (18 checks)
  ceedcpu-np2      residual 1.2e-15, Jacobian action 4.7e-16 (18 checks)
  gpuref-np1       residual 9.0e-16, Jacobian action 4.0e-16 (18 checks)
  gpushared-np1    residual 9.0e-16, Jacobian action 4.0e-16 (18 checks)
  t-ceedcpu-np1    residual 9.5e-16, Jacobian action 4.2e-16 (12 checks)
  t-ceedcpu-np2    residual 1.1e-15, Jacobian action 3.6e-16 (12 checks)
  t-gpuref-np1     residual 9.7e-16, Jacobian action 3.9e-16 (12 checks)
  t-gpuref-np2     residual 1.0e-15, Jacobian action 4.1e-16 (12 checks)
