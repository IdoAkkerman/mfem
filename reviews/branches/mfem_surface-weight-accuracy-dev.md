# Review: mfem/surface-weight-accuracy-dev
Base: master @ b4e31481f; own commits: 1 (4958999f8); size: 9 files, +112/-27.
Purpose: compute the area element |J1 x J2| and the 3x2 left inverse from cross products
instead of sqrt(EG-F^2), for accuracy on thin surface elements. This changes
DenseMatrix::Weight, kernels::CalcLeftInverse<3,2> (so CalcInverse and
ElementTransformation::InverseJacobian), future::weight, the Det2DSurface geometric-factor
kernel, the PA diffusion and vector-diffusion setup, and batched LOR.
Verdict: ready (algebra verified; results change only at round-off level)
Counts: bug 0, should fix 0, nit 3

Checks done:
- Index mapping verified for all 7 sites (column-major d: a=(d0,d1,d2), b=(d3,d4,d5);
  left_inv is 2x3 column-major). Row 0 = (b x n)/|n|^2 = ((b.b)a-(a.b)b)/|n|^2 and
  row 1 = (n x a)/|n|^2 = ((a.a)b-(a.b)a)/|n|^2, the same as (A^T A)^{-1}A^T.
- Numerically (script, 1000 random 3x2 matrices): L A = I to 1e-9, and the old and new left
  inverses agree to 1e-8 relative.
- Equivalence and orientation: |a x b|^2 = |a|^2|b|^2-(a.b)^2 exactly (Lagrange identity),
  and the left inverse is unique, so there is no sign or orientation change. For existing
  meshes, only round-off-level differences are possible. Bitwise-compared reference outputs
  (if any) could change in the last digits.
- Degenerate elements: before, the result could be NaN (negative under sqrt); now it is 0 for
  the weight and inf for the inverse. Neither is meaningful, but no new failure appears.
- No other `E*G-F*F` sites remain in fem/, linalg/, mesh/ (grep).
- astyle clean; regression test fails with the old formula (weight 0 / inf inverse) and is
  in an already registered file; CHANGELOG entry present.

## Bugs
none

## Should fix
none

## Nits
### N1. Tested only in host code
Only `DenseMatrix::Weight`, `future::weight` and `CalcInverse` are tested. The device/PA
paths (fem/qinterp/det.hpp, PA diffusion setup, LOR) have no direct thin-element test. They
are mechanical copies of the same formula, and I verified them by inspection.
### N2. Repeated code
The cross-product snippet now appears 6 times. A `MFEM_HOST_DEVICE` helper in
linalg/kernels.hpp (e.g. `kernels::Cross3`/`Weight3x2`) would remove the repetition. PA
diffusion still computes E, F, G for the adjugate (correct, no cancellation there).
### N3. Test name
The test name "DenseMatrix Weight of thin 3x2 matrices" also covers the left inverse and
future::weight. A broader name such as "Thin 3x2 Jacobians" would fit. The left-inverse
tolerance 100*eps/delta (~6e-6) is loose but justified in the comment.

## Good
- Small, focused, well-explained commit; the comments state why.
- The regression test uses exactly representable data, so the expected value is known to
  round-off.
- All implementations (host, device, tensor) are updated together.
