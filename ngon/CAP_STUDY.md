# Can the cap keep more than C0? (decision 4)

Script: `ngon/cap_study.py` (NumPy only; `python3 cap_study.py n p...`).
The spaces are null spaces of row constraints over the C0 DOFs of the
blocks (the C^k conditions of a row = vanishing derivative jumps of order
1..k at the cut); the design space S0 is reproduced exactly (same dimension,
same range as `verify_cells.Cell.P`, checked to 1e-15). Geometry: harmonic
fit of the straight polygon in each space (boundary = the exact C0 split),
coarse level, transferred exactly to the refined levels. Measured: the
dimension, the constants in the space (PoU), nesting (distance of the
transferred coarse space from the fine one), the geometry in the fine
space, the Jacobian ratio min/max, the L2 and H1 errors of the L2
projection of sin(2x+1) cos(3y) and their rates. Halves s = p + 1 per
spoke, uniform knots, refinement factors 1, 2, 4, 8.

Variants:
- S0 design: C^(p-1) on the rows j < m (fixed parametric cap), cap rows C0;
- S1: C^(p-1) on every row (no cap);
- S2: C^(p-1) on rows j < m, C^1 on the cap rows (p = 3);
- S3: C^(p-1) on every row except the last one (through the centre DOF).

## Triangle (n = 3)

| p | space | dim (r=1..8) | nested | J min/max r=1 -> r=8 | L2 r=8 | rate L2 | H1 r=8 | rate H1 |
|---|-------|--------------|--------|----------------------|--------|---------|--------|---------|
| 2 | S0 | 52 157 529 1921 | 5e-16 | 9.8e-2 -> 7.6e-2 | 5.2e-7 | 3.00 | 2.0e-4 | 2.01 |
| 2 | S1 | 46 145 505 1873 | 4e-16 | 1.3e-3 -> 1.9e-5 | 7.5e-7 | 3.15 | 2.8e-4 | 2.10 |
| 2 | S3 | 49 148 508 1876 | **1e-1** | 1.0e-1 -> 8.2e-2 | 1.2e-5 | 1.42 | 7.2e-3 | 0.31 |
| 3 | S0 | 103 301 985 3505 | 7e-16 | 5.7e-2 -> 4.1e-2 | 2.3e-9 | 4.10 | 1.2e-6 | 3.11 |
| 3 | S1 | 87 267 915 3363 | 2e-15 | 3.4e-7 -> 7.9e-11 | 4.6e-8 | 4.33 | 2.0e-5 | 3.50 |
| 3 | S2 | 94 283 949 3433 | 7e-16 | 1.8e-3 -> 2.6e-5 | 9.7e-9 | 4.36 | 5.2e-6 | 3.35 |
| 3 | S3 | 92 272 920 3368 | **1e-1** | 7.4e-2 -> 5.8e-2 | 2.0e-6 | 1.44 | 2.8e-3 | 0.30 |

## Pentagon (n = 5, p = 2, r = 1, 2, 4)

| space | nested | J min/max | L2 r=4 | rate L2 | H1 r=4 | rate H1 |
|-------|--------|-----------|--------|---------|--------|---------|
| S0 | 4e-16 | 2.5e-1 -> 2.3e-1 | 5.6e-5 | 3.02 | 5.3e-3 | 2.06 |
| S1 | 3e-16 | 5.1e-3 -> 3.1e-4 | 2.3e-4 | 3.40 | 1.5e-2 | 2.38 |
| S3 | **9e-2** | 2.6e-1 -> 2.4e-1 | 5.9e-4 | 1.12 | 3.5e-2 | 0.37 |

## Conclusion

Keep the C0 cap (S0). Every space with smoothness across all cuts at the
centre (S1, and S2 with only C^1 in the cap) is nested and contains the
constants, but **its geometry is singular at the centre point**: the
Jacobian ratio goes to zero under refinement (by about 4x per level for
C^1, faster for C^2), i.e. det J = 0 at the centre, the parametric C^1
conditions of n != 4 blocks meeting at a point force the derivatives of
every function, the geometry included, to vanish there. The errors are
also larger than with S0 at equal refinement (S1: 1.4x-20x), and there is
no local non-negative basis for S1/S2 (only null-space bases; the design's
E-construction needs the rows not to overlap, which they do in the cap).
Leaving only the centre row C0 (S3) is not a fixed parametric cap: it is
not nested (distance 0.1) and loses convergence (H1 rate ~0.3).
So none of the variants passes the acceptance test (rank, nesting, PoU,
non-negativity, optimal rates with a regular geometry); S0 passes all.
