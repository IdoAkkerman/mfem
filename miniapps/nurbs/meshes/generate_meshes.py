# miniapps/nurbs/meshes/generate_meshes.py
"""Generate analytically distorted 2D single-patch NURBS meshes for MFEM.

By default writes 5 meshes into ``miniapps/nurbs/meshes/`` (the directory
containing this script, so MFEM's ``copy_miniapps_nurbs_data`` CMake target
syncs them into ``build/miniapps/nurbs/meshes/`` automatically):

  square-nurbs-deformed-d000.mesh   distortion = 0.00  (affine reference)
  square-nurbs-deformed-d020.mesh   distortion = 0.20
  square-nurbs-deformed-d040.mesh   distortion = 0.40
  square-nurbs-deformed-d060.mesh   distortion = 0.60
  square-nurbs-deformed-d080.mesh   distortion = 0.80

Analytic mapping on [0, 1]^2 (A = 2*pi*xi, B = 2*pi*eta):
    x(xi, eta) = xi  + eps / (2*pi) * sin(A) * sin(B)
    y(xi, eta) = eta + eps / (2*pi) * sin(A) * sin(B)

The displacement vanishes on the entire boundary, preserving the unit square.
All meshes share identical topology, degree p, and knot vectors (only interior
control points move), so every distortion level has the exact same DoF count
at any refinement level.

In addition to embedding the distortion metrics in each ``.mesh`` header, the
script prints ready-to-paste TOML blocks for ``runs.<name>.toml``
(``[path_aliases.mesh]`` and ``[path_metadata.mesh.*]``) and
``style.global.toml`` (``[labels.series]`` and ``[labels.facet]``) so the
``distortion`` metadata column is populated automatically in ``results.db``.

Usage:
  python miniapps/nurbs/meshes/generate_meshes.py
  python miniapps/nurbs/meshes/generate_meshes.py --eps 0.0 0.1 0.25 0.5 0.75
  python miniapps/nurbs/meshes/generate_meshes.py --emit-toml /tmp/distortion_snippet.toml
"""

from __future__ import annotations

import argparse
import dataclasses
import math
from pathlib import Path

import numpy as np

DEFAULT_ORDER = 2
DEFAULT_NEL = 4
DEFAULT_EPS = (0.0, 0.2, 0.4, 0.6, 0.8)


@dataclasses.dataclass(frozen=True)
class MeshMetrics:
    """Exact discrete B-spline geometry distortion diagnostics."""

    alias: str
    filename: str
    eps: float
    separable: bool
    min_det_j: float
    max_det_j: float
    det_j_ratio: float
    max_jac_cond: float
    geo_cond_bound: float


def build_open_uniform_knots(order: int, nel: int) -> np.ndarray:
    """Construct an open uniform knot vector on [0, 1] with ``nel`` spans."""
    if order < 1:
        raise ValueError(f"order must be >= 1 (got {order}).")
    if nel < 1:
        raise ValueError(f"nel must be >= 1 (got {nel}).")
    return np.r_[[0.0] * order, np.linspace(0.0, 1.0, nel + 1), [1.0] * order]


def greville_abscissae(knots: np.ndarray, order: int) -> np.ndarray:
    """Compute Greville abscissae for each B-spline basis function."""
    n_cp = len(knots) - order - 1
    return np.array(
        [knots[i + 1 : i + order + 1].mean() for i in range(n_cp)],
        dtype=float,
    )


def analytic_map(
    xi: np.ndarray, eta: np.ndarray, eps: float
) -> tuple[np.ndarray, np.ndarray]:
    """Analytic unit-square-preserving distortion map."""
    u = (eps / (2.0 * np.pi)) * np.sin(2.0 * np.pi * xi) * np.sin(2.0 * np.pi * eta)
    return xi + u, eta + u


def control_net(
    knots: np.ndarray, order: int, eps: float
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate control point coordinates X[b, a], Y[b, a] (axis0=eta, axis1=xi)."""
    g = greville_abscissae(knots, order)
    xi_grid, eta_grid = np.meshgrid(g, g)
    return analytic_map(xi_grid, eta_grid, eps)


def bspline_basis_and_deriv(
    knots: np.ndarray, order: int, pts: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Pure-NumPy Cox-de Boor evaluation of B-spline basis and 1st derivatives."""
    knots = np.asarray(knots, dtype=float)
    pts = np.asarray(pts, dtype=float)
    m = len(knots) - 1
    n_cp = m - order

    basis = np.zeros((len(pts), m), dtype=float)
    for i in range(m):
        in_span = (pts >= knots[i]) & (pts < knots[i + 1])
        if knots[i] < knots[i + 1] and knots[i + 1] == knots[-1]:
            in_span = in_span | (pts == knots[-1])
        basis[:, i] = in_span.astype(float)

    prev = basis
    for k in range(1, order + 1):
        n_cur = m - k
        cur = np.zeros((len(pts), n_cur), dtype=float)
        for i in range(n_cur):
            d1 = knots[i + k] - knots[i]
            d2 = knots[i + k + 1] - knots[i + 1]
            t1 = ((pts - knots[i]) / d1) * prev[:, i] if d1 > 0.0 else 0.0
            t2 = ((knots[i + k + 1] - pts) / d2) * prev[:, i + 1] if d2 > 0.0 else 0.0
            cur[:, i] = t1 + t2
        if k == order:
            deriv = np.zeros((len(pts), n_cp), dtype=float)
            for i in range(n_cp):
                d1 = knots[i + order] - knots[i]
                d2 = knots[i + order + 1] - knots[i + 1]
                t1 = (order / d1) * prev[:, i] if d1 > 0.0 else 0.0
                t2 = (order / d2) * prev[:, i + 1] if d2 > 0.0 else 0.0
                deriv[:, i] = t1 - t2
            return cur, deriv
        prev = cur
    raise RuntimeError("order must be >= 1")


def evaluate_jacobian_metrics(
    knots: np.ndarray,
    order: int,
    X: np.ndarray,
    Y: np.ndarray,
    *,
    alias: str,
    filename: str,
    eps: float,
    samples: int = 200,
) -> MeshMetrics:
    """Compute Jacobian determinant and Sangalli-Tani metric distortion bounds."""
    s = np.linspace(0.0, 1.0, samples)
    N, dN = bspline_basis_and_deriv(knots, order, s)

    # X[b, a] has axis0 = eta (b), axis1 = xi (a)
    xxi = N @ X @ dN.T
    xeta = dN @ X @ N.T
    yxi = N @ Y @ dN.T
    yeta = dN @ Y @ N.T
    det_j = xxi * yeta - xeta * yxi

    min_det = float(det_j.min())
    max_det = float(det_j.max())
    if not math.isfinite(min_det) or min_det <= 0.0:
        raise ValueError(
            f"Distortion eps={eps} produces an inverted/singular B-spline mesh "
            f"(min det(J) = {min_det:.6g} <= 0)."
        )

    # 2x2 singular values of J from invariants of J^T J:
    # eigenvalues of K_geo = det(J) * J^{-1} J^{-T} are sigma_1/sigma_2 and sigma_2/sigma_1.
    frob2 = xxi**2 + xeta**2 + yxi**2 + yeta**2
    disc = np.sqrt(np.maximum(0.0, frob2**2 - 4.0 * det_j**2))
    lam_max = 0.5 * (frob2 + disc)
    lam_min = np.maximum(0.5 * (frob2 - disc), 1e-30)
    max_jac_cond = float(np.sqrt(lam_max / lam_min).max())

    return MeshMetrics(
        alias=alias,
        filename=filename,
        eps=float(eps),
        separable=(abs(eps) <= 1e-15),
        min_det_j=min_det,
        max_det_j=max_det,
        det_j_ratio=max_det / min_det,
        max_jac_cond=max_jac_cond,
        geo_cond_bound=max_jac_cond**2,
    )


def eps_to_tag(eps: float) -> str:
    """Format distortion amplitude cleanly into an identifier tag (e.g. 0.2 -> 'd020')."""
    if not math.isfinite(eps) or eps < 0.0:
        raise ValueError(f"Distortion eps must be finite and >= 0 (got {eps!r}).")
    pct = eps * 100.0
    if abs(pct - round(pct)) < 1e-9:
        return f"d{int(round(pct)):03d}"
    clean = f"{pct:.4f}".rstrip("0").rstrip(".").replace(".", "p")
    return f"d{clean}"


def _fmt_toml_float(val: float) -> str:
    s = f"{val:g}"
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s


def write_nurbs_mesh(
    path: Path,
    knots: np.ndarray,
    order: int,
    nel: int,
    X: np.ndarray,
    Y: np.ndarray,
    metrics: MeshMetrics,
) -> None:
    """Write a valid MFEM NURBS mesh v1.0 file with distortion metadata comments."""
    n_cp = len(knots) - order - 1
    kv = " ".join(f"{k:g}" for k in knots)
    lines = [
        "MFEM NURBS mesh v1.0",
        "",
        f"# unit square, p={order}, {nel}x{nel} elements",
        f"# distortion = {_fmt_toml_float(metrics.eps)}",
        f"# separable = {'true' if metrics.separable else 'false'}",
        f"# min_det_j = {metrics.min_det_j:.6f}",
        f"# max_det_j = {metrics.max_det_j:.6f}",
        f"# det_j_ratio = {metrics.det_j_ratio:.6f}",
        f"# max_jac_cond = {metrics.max_jac_cond:.6f}",
        f"# geo_cond_bound = {metrics.geo_cond_bound:.6f}",
        "",
        "dimension",
        "2",
        "",
        "elements",
        "1",
        "1 3 0 1 2 3",
        "",
        "boundary",
        "4",
        "1 1 0 1",
        "2 1 1 2",
        "3 1 2 3",
        "4 1 3 0",
        "",
        "edges",
        "4",
        "0 0 1",
        "1 1 2",
        "0 3 2",
        "1 0 3",
        "",
        "vertices",
        "4",
        "",
        "patches",
        "",
        "# Patch 1",
        "",
        "knotvectors",
        "2",
        f"{order} {n_cp} {kv}",
        f"{order} {n_cp} {kv}",
        "",
        "dimension",
        "2",
        "",
        "controlpoints",
    ]
    for b in range(n_cp):  # xi index runs fastest
        for a in range(n_cp):
            lines.append(f"{X[b, a]:.16g} {Y[b, a]:.16g} 1")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def format_toml_snippet(all_metrics: list[MeshMetrics]) -> str:
    """Build copy-pasteable TOML blocks for runs.<name>.toml and style.global.toml."""
    lines = [
        "# --- Paste into configs/runs.<name>.toml ---",
        "[path_aliases.mesh]",
    ]
    for m in all_metrics:
        lines.append(f'{m.alias} = "meshes/{m.filename}"')
    lines.append("")

    for m in all_metrics:
        lines.extend(
            [
                f"[path_metadata.mesh.{m.alias}]",
                f"distortion = {_fmt_toml_float(m.eps)}",
                f"separable = {'true' if m.separable else 'false'}",
                f"min_det_j = {m.min_det_j:.6f}",
                f"det_j_ratio = {m.det_j_ratio:.6f}",
                f"max_jac_cond = {m.max_jac_cond:.6f}",
                f"geo_cond_bound = {m.geo_cond_bound:.6f}",
                "",
            ]
        )

    lines.append("# --- Paste into configs/style.global.toml ---")
    lines.append("[labels.series]")
    for m in all_metrics:
        lbl = "Affine ($d = 0$)" if m.separable else f"Distortion $d = {m.eps:.2f}$"
        lines.append(f'{m.alias} = "{lbl}"')
    lines.append("")
    lines.append("[labels.facet]")
    for m in all_metrics:
        lbl = "Affine ($d = 0$)" if m.separable else f"Distortion $d = {m.eps:.2f}$"
        lines.append(f'{m.alias} = "{lbl}"')
    lines.append("")
    return "\n".join(lines)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Generate analytically distorted 2D NURBS meshes for MFEM and emit "
            "kronecker_simulations TOML alias/metadata snippets."
        )
    )
    parser.add_argument(
        "--eps",
        type=float,
        nargs="+",
        default=list(DEFAULT_EPS),
        help="Distortion amplitudes eps >= 0 (default: 0.0 0.2 0.4 0.6 0.8).",
    )
    parser.add_argument(
        "-p",
        "--order",
        type=int,
        default=DEFAULT_ORDER,
        help=f"Base NURBS polynomial degree (default: {DEFAULT_ORDER}).",
    )
    parser.add_argument(
        "--nel",
        type=int,
        default=DEFAULT_NEL,
        help=f"Base elements per direction (default: {DEFAULT_NEL}).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory (default: directory containing this script).",
    )
    parser.add_argument(
        "--samples",
        type=int,
        default=200,
        help="1D sampling points for discrete Jacobian diagnostics (default: 200).",
    )
    parser.add_argument(
        "--emit-toml",
        type=Path,
        default=None,
        help="Optional file path to save the generated TOML alias/metadata snippet.",
    )
    return parser


def main() -> int:
    args = _build_parser().parse_args()
    out_dir = (
        args.out_dir.resolve()
        if args.out_dir is not None
        else Path(__file__).resolve().parent
    )
    out_dir.mkdir(parents=True, exist_ok=True)

    knots = build_open_uniform_knots(args.order, args.nel)
    all_metrics: list[MeshMetrics] = []
    seen_tags: set[str] = set()

    for eps in args.eps:
        tag = eps_to_tag(eps)
        if tag in seen_tags:
            raise ValueError(f"Duplicate distortion tag {tag!r} from --eps {args.eps}.")
        seen_tags.add(tag)

        alias = f"square_{tag}"
        filename = f"square-nurbs-deformed-{tag}.mesh"
        X, Y = control_net(knots, args.order, eps)
        metrics = evaluate_jacobian_metrics(
            knots,
            args.order,
            X,
            Y,
            alias=alias,
            filename=filename,
            eps=eps,
            samples=args.samples,
        )
        write_nurbs_mesh(out_dir / filename, knots, args.order, args.nel, X, Y, metrics)
        all_metrics.append(metrics)
        print(
            f"[OK] {filename:<34} alias={alias:<12} eps={metrics.eps:.2f} "
            f"min_detJ={metrics.min_det_j:.4f} max_condJ={metrics.max_jac_cond:.4f} "
            f"geo_bound={metrics.geo_cond_bound:.4f}"
        )

    snippet = format_toml_snippet(all_metrics)
    print("\n" + snippet)

    if args.emit_toml is not None:
        args.emit_toml.parent.mkdir(parents=True, exist_ok=True)
        args.emit_toml.write_text(snippet, encoding="utf-8")
        print(f"[TOML] Wrote snippet to {args.emit_toml}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
