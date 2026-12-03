// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

#include "kronecker.hpp"

#include <cmath>
#include <utility>

#if defined(__GNUC__) || defined(__clang__)
#define MFEM_KRON_RESTRICT __restrict__
#elif defined(_MSC_VER)
#define MFEM_KRON_RESTRICT __restrict
#else
#define MFEM_KRON_RESTRICT
#endif

#ifdef MFEM_USE_LAPACK
extern "C" void dgemm_(char *, char *, int *, int *, int *, double *, double *,
                       int *, double *, int *, double *, double *, int *);
extern "C" void sgemm_(char *, char *, int *, int *, int *, float *, float *,
                       int *, float *, int *, float *, float *, int *);
#endif

namespace mfem {

namespace {

void ContractBlockedCPPImpl(size_t L, size_t R, size_t m, size_t n,
                            const real_t *MFEM_KRON_RESTRICT a_ptr,
                            const real_t *MFEM_KRON_RESTRICT x_ptr,
                            real_t *MFEM_KRON_RESTRICT y_ptr) {
  constexpr size_t kMBlk = 64;
  constexpr size_t kKBlk = 32;
  constexpr size_t kRBlk = 32;
  constexpr size_t kLBlk = 64;

  if (L == 1) {
    for (size_t r0 = 0; r0 < R; r0 += kRBlk) {
      const size_t r1 = std::min(r0 + kRBlk, R);
      for (size_t i0 = 0; i0 < m; i0 += kMBlk) {
        const size_t i1 = std::min(i0 + kMBlk, m);
        for (size_t j0 = 0; j0 < n; j0 += kKBlk) {
          const size_t j1 = std::min(j0 + kKBlk, n);
          size_t r = r0;
          for (; r + 4 <= r1; r += 4) {
            real_t *MFEM_KRON_RESTRICT y0 = y_ptr + (r + 0) * m;
            real_t *MFEM_KRON_RESTRICT y1 = y_ptr + (r + 1) * m;
            real_t *MFEM_KRON_RESTRICT y2 = y_ptr + (r + 2) * m;
            real_t *MFEM_KRON_RESTRICT y3 = y_ptr + (r + 3) * m;
            if (j0 == 0) {
              for (size_t i = i0; i < i1; ++i) {
                y0[i] = real_t(0);
                y1[i] = real_t(0);
                y2[i] = real_t(0);
                y3[i] = real_t(0);
              }
            }
            for (size_t j = j0; j < j1; ++j) {
              const real_t *MFEM_KRON_RESTRICT ac = a_ptr + j * m;
              const real_t x0 = x_ptr[j + (r + 0) * n];
              const real_t x1 = x_ptr[j + (r + 1) * n];
              const real_t x2 = x_ptr[j + (r + 2) * n];
              const real_t x3 = x_ptr[j + (r + 3) * n];
              for (size_t i = i0; i < i1; ++i) {
                const real_t a = ac[i];
                y0[i] += a * x0;
                y1[i] += a * x1;
                y2[i] += a * x2;
                y3[i] += a * x3;
              }
            }
          }
          for (; r < r1; ++r) {
            real_t *MFEM_KRON_RESTRICT y0 = y_ptr + r * m;
            if (j0 == 0) {
              for (size_t i = i0; i < i1; ++i) {
                y0[i] = real_t(0);
              }
            }
            for (size_t j = j0; j < j1; ++j) {
              const real_t *MFEM_KRON_RESTRICT ac = a_ptr + j * m;
              const real_t x0 = x_ptr[j + r * n];
              for (size_t i = i0; i < i1; ++i) {
                y0[i] += ac[i] * x0;
              }
            }
          }
        }
      }
    }
    return;
  }

  // L > 1: unit-stride inner loop over l, 4-way register-blocked over i.
  const size_t x_stride = L * n;
  const size_t y_stride = L * m;
  for (size_t r = 0; r < R; ++r) {
    const real_t *MFEM_KRON_RESTRICT xr = x_ptr + r * x_stride;
    real_t *MFEM_KRON_RESTRICT yr = y_ptr + r * y_stride;
    for (size_t i0 = 0; i0 < m; i0 += kRBlk) {
      const size_t i1 = std::min(i0 + kRBlk, m);
      for (size_t l0 = 0; l0 < L; l0 += kLBlk) {
        const size_t l1 = std::min(l0 + kLBlk, L);
        for (size_t j0 = 0; j0 < n; j0 += kKBlk) {
          const size_t j1 = std::min(j0 + kKBlk, n);
          size_t i = i0;
          for (; i + 4 <= i1; i += 4) {
            real_t *MFEM_KRON_RESTRICT y0 = yr + (i + 0) * L;
            real_t *MFEM_KRON_RESTRICT y1 = yr + (i + 1) * L;
            real_t *MFEM_KRON_RESTRICT y2 = yr + (i + 2) * L;
            real_t *MFEM_KRON_RESTRICT y3 = yr + (i + 3) * L;
            if (j0 == 0) {
              for (size_t l = l0; l < l1; ++l) {
                y0[l] = real_t(0);
                y1[l] = real_t(0);
                y2[l] = real_t(0);
                y3[l] = real_t(0);
              }
            }
            for (size_t j = j0; j < j1; ++j) {
              const real_t *MFEM_KRON_RESTRICT xc = xr + j * L;
              const real_t a0 = a_ptr[(i + 0) + j * m];
              const real_t a1 = a_ptr[(i + 1) + j * m];
              const real_t a2 = a_ptr[(i + 2) + j * m];
              const real_t a3 = a_ptr[(i + 3) + j * m];
              for (size_t l = l0; l < l1; ++l) {
                const real_t x = xc[l];
                y0[l] += x * a0;
                y1[l] += x * a1;
                y2[l] += x * a2;
                y3[l] += x * a3;
              }
            }
          }
          for (; i < i1; ++i) {
            real_t *MFEM_KRON_RESTRICT y0 = yr + i * L;
            if (j0 == 0) {
              for (size_t l = l0; l < l1; ++l) {
                y0[l] = real_t(0);
              }
            }
            for (size_t j = j0; j < j1; ++j) {
              const real_t *MFEM_KRON_RESTRICT xc = xr + j * L;
              const real_t a0 = a_ptr[i + j * m];
              for (size_t l = l0; l < l1; ++l) {
                y0[l] += xc[l] * a0;
              }
            }
          }
        }
      }
    }
  }
}

void ContractBandImpl(size_t L, size_t R, size_t m, size_t n, size_t bw,
                      const real_t *MFEM_KRON_RESTRICT a_ptr,
                      const real_t *MFEM_KRON_RESTRICT x_ptr,
                      real_t *MFEM_KRON_RESTRICT y_ptr) {
  const size_t stride = 2 * bw + 1;

  if (L == 1) {
    size_t r = 0;
    for (; r + 4 <= R; r += 4) {
      const real_t *MFEM_KRON_RESTRICT x0 = x_ptr + (r + 0) * n;
      const real_t *MFEM_KRON_RESTRICT x1 = x_ptr + (r + 1) * n;
      const real_t *MFEM_KRON_RESTRICT x2 = x_ptr + (r + 2) * n;
      const real_t *MFEM_KRON_RESTRICT x3 = x_ptr + (r + 3) * n;
      real_t *MFEM_KRON_RESTRICT y0 = y_ptr + (r + 0) * m;
      real_t *MFEM_KRON_RESTRICT y1 = y_ptr + (r + 1) * m;
      real_t *MFEM_KRON_RESTRICT y2 = y_ptr + (r + 2) * m;
      real_t *MFEM_KRON_RESTRICT y3 = y_ptr + (r + 3) * m;
      for (size_t i = 0; i < m; ++i) {
        const size_t j_begin = (i > bw) ? (i - bw) : 0;
        const size_t j_end = (bw < n && i < n - bw) ? (i + bw + 1) : n;
        const real_t *MFEM_KRON_RESTRICT a_row = a_ptr + i * stride;
        real_t s0 = real_t(0);
        real_t s1 = real_t(0);
        real_t s2 = real_t(0);
        real_t s3 = real_t(0);
        for (size_t j = j_begin; j < j_end; ++j) {
          const real_t a = a_row[(j + bw) - i];
          s0 += a * x0[j];
          s1 += a * x1[j];
          s2 += a * x2[j];
          s3 += a * x3[j];
        }
        y0[i] = s0;
        y1[i] = s1;
        y2[i] = s2;
        y3[i] = s3;
      }
    }
    for (; r < R; ++r) {
      const real_t *MFEM_KRON_RESTRICT x0 = x_ptr + r * n;
      real_t *MFEM_KRON_RESTRICT y0 = y_ptr + r * m;
      for (size_t i = 0; i < m; ++i) {
        const size_t j_begin = (i > bw) ? (i - bw) : 0;
        const size_t j_end = (bw < n && i < n - bw) ? (i + bw + 1) : n;
        const real_t *MFEM_KRON_RESTRICT a_row = a_ptr + i * stride;
        real_t s0 = real_t(0);
        for (size_t j = j_begin; j < j_end; ++j) {
          s0 += a_row[(j + bw) - i] * x0[j];
        }
        y0[i] = s0;
      }
    }
    return;
  }

  // L > 1: unit-stride inner loop over l, L1-blocked per output row.
  constexpr size_t kLBlk = 64;
  const size_t x_stride = L * n;
  const size_t y_stride = L * m;
  for (size_t r = 0; r < R; ++r) {
    const real_t *MFEM_KRON_RESTRICT xr = x_ptr + r * x_stride;
    real_t *MFEM_KRON_RESTRICT yr = y_ptr + r * y_stride;
    for (size_t i = 0; i < m; ++i) {
      const size_t j_begin = (i > bw) ? (i - bw) : 0;
      const size_t j_end = (bw < n && i < n - bw) ? (i + bw + 1) : n;
      const real_t *MFEM_KRON_RESTRICT a_row = a_ptr + i * stride;
      real_t *MFEM_KRON_RESTRICT yi = yr + i * L;
      if (j_begin >= j_end) {
        std::fill_n(yi, L, real_t(0));
        continue;
      }
      for (size_t l0 = 0; l0 < L; l0 += kLBlk) {
        const size_t l1 = std::min(l0 + kLBlk, L);
        {
          const real_t a0 = a_row[(j_begin + bw) - i];
          const real_t *MFEM_KRON_RESTRICT xc = xr + j_begin * L;
          for (size_t l = l0; l < l1; ++l) {
            yi[l] = a0 * xc[l];
          }
        }
        for (size_t j = j_begin + 1; j < j_end; ++j) {
          const real_t a = a_row[(j + bw) - i];
          const real_t *MFEM_KRON_RESTRICT xc = xr + j * L;
          for (size_t l = l0; l < l1; ++l) {
            yi[l] += a * xc[l];
          }
        }
      }
    }
  }
}

} // namespace

bool KroneckerProductOperatorBase::IsBackendAvailable(ContractionBackend b) {
  switch (b) {
  case ContractionBackend::Auto:
  case ContractionBackend::BlockedCPP:
    return true;
  case ContractionBackend::BLAS:
#ifdef MFEM_USE_LAPACK
    return true;
#else
    return false;
#endif
  }
  return false;
}

void KroneckerProductOperatorBase::SetBackend(ContractionBackend b) {
  if (b == ContractionBackend::BLAS && !IsBackendAvailable(b)) {
    MFEM_WARNING("ContractionBackend::BLAS requested without "
                 "MFEM_USE_LAPACK; falling back to BlockedCPP.");
    backend = ContractionBackend::BlockedCPP;
    return;
  }
  backend = b;
}

size_t KroneckerProductOperatorBase::CheckedMulSize(size_t a, size_t b) {
  if (a == 0 || b == 0) {
    return 0;
  }
  MFEM_VERIFY(a <= std::numeric_limits<size_t>::max() / b,
              "Integer overflow computing Kronecker operator dimensions.");
  return a * b;
}

int KroneckerProductOperatorBase::CheckedSizeToInt(size_t v) {
  MFEM_VERIFY(v <= static_cast<size_t>(std::numeric_limits<int>::max()),
              "Kronecker operator size exceeds int capacity.");
  return static_cast<int>(v);
}

int KroneckerProductOperatorBase::FactorHeight(const FactorMatrix &mat) {
  return std::visit([](const auto &m) { return m.Height(); }, mat);
}

int KroneckerProductOperatorBase::FactorWidth(const FactorMatrix &mat) {
  return std::visit([](const auto &m) { return m.Width(); }, mat);
}

const Matrix &
KroneckerProductOperatorBase::FactorAsMatrix(const FactorMatrix &mat) {
  return std::visit([](const auto &m) -> const Matrix & { return m; }, mat);
}

double KroneckerProductOperatorBase::FactorWork(const FactorMatrix &mat) {
  if (const auto *bm = std::get_if<BandMatrix>(&mat)) {
    const size_t m = static_cast<size_t>(bm->Height());
    const size_t n = static_cast<size_t>(bm->Width());
    const size_t bw = static_cast<size_t>(bm->GetBandWidth());
    size_t nnz = 0;
    for (size_t i = 0; i < m; ++i) {
      const size_t j_begin = (i > bw) ? (i - bw) : 0;
      const size_t j_end = (bw < n && i < n - bw) ? (i + bw + 1) : n;
      if (j_end > j_begin) {
        nnz += j_end - j_begin;
      }
    }
    return static_cast<double>(std::max<size_t>(nnz, 1));
  }

  const auto &dm = std::get<DenseMatrix>(mat);
  return static_cast<double>(dm.Height()) * static_cast<double>(dm.Width());
}

void KroneckerProductOperatorBase::ValidateAndTranspose(const FactorMatrix &src,
                                                        FactorMatrix &dst) {
  const int m_i = FactorHeight(src);
  const int n_i = FactorWidth(src);
  MFEM_VERIFY(m_i > 0 && n_i > 0,
              "Kronecker factors must have positive dimensions.");

  if (const auto *dm = std::get_if<DenseMatrix>(&src)) {
    dm->HostRead();
    DenseMatrix dt;
    dt.Transpose(*dm);
    dt.HostRead();
    dst = std::move(dt);
    return;
  }

  const auto &bm = std::get<BandMatrix>(src);
  const int bw_i = bm.GetBandWidth();
  MFEM_VERIFY(bw_i >= 0, "BandMatrix factor must have non-negative bandwidth.");

  const real_t *src_ptr = bm.HostRead();
  const size_t m = static_cast<size_t>(m_i);
  const size_t n = static_cast<size_t>(n_i);
  const size_t bw = static_cast<size_t>(bw_i);
  const size_t stride = 2 * bw + 1;

  if (m_i > bw_i) {
    BandMatrix bt(n_i, m_i, bw_i);
    real_t *dst_ptr = bt.HostWrite();
    for (size_t i = 0; i < m; ++i) {
      const size_t j_begin = (i > bw) ? (i - bw) : 0;
      const size_t j_end = (bw < n && i < n - bw) ? (i + bw + 1) : n;
      const real_t *src_row = src_ptr + i * stride;
      for (size_t j = j_begin; j < j_end; ++j) {
        dst_ptr[((i + bw) - j) + j * stride] = src_row[(j + bw) - i];
      }
    }
    bt.HostRead();
    dst = std::move(bt);
  } else {
    // BandMatrix requires width > bandwidth; when m <= bw the transpose is
    // more compact as a DenseMatrix (n * m < n * (2 * bw + 1)).
    DenseMatrix dt(n_i, m_i);
    real_t *dst_ptr = dt.HostWrite();
    std::fill_n(dst_ptr, CheckedMulSize(n, m), real_t(0));
    for (size_t i = 0; i < m; ++i) {
      const size_t j_begin = (i > bw) ? (i - bw) : 0;
      const size_t j_end = (bw < n && i < n - bw) ? (i + bw + 1) : n;
      const real_t *src_row = src_ptr + i * stride;
      for (size_t j = j_begin; j < j_end; ++j) {
        dst_ptr[j + i * n] = src_row[(j + bw) - i];
      }
    }
    dt.HostRead();
    dst = std::move(dt);
  }
}

void KroneckerProductOperatorBase::BuildEvenOdd(const FactorMatrix &mat,
                                                EvenOddFactor &eo) {
  eo.type = SymmetryType::None;
  eo.even_idx.DeleteAll();
  eo.odd_idx.DeleteAll();

  const auto *dm = std::get_if<DenseMatrix>(&mat);
  if (dm == nullptr) {
    return;
  }

  const DenseMatrix &A = *dm;
  const size_t m = static_cast<size_t>(A.Height());
  const size_t n = static_cast<size_t>(A.Width());
  constexpr size_t kMinDim = 8;
  if (m < kMinDim || n < kMinDim) {
    return;
  }

  const real_t *a_ptr = A.HostRead();
  real_t max_abs = real_t(0);
  const size_t total = CheckedMulSize(m, n);
  for (size_t idx = 0; idx < total; ++idx) {
    const real_t v = std::abs(a_ptr[idx]);
    if (v > max_abs) {
      max_abs = v;
    }
  }
  if (max_abs == real_t(0)) {
    return;
  }

#ifdef MFEM_USE_SINGLE
  constexpr real_t kRelTol = real_t(32.0);
#else
  constexpr real_t kRelTol = real_t(1000.0);
#endif
  const real_t tol = kRelTol * std::numeric_limits<real_t>::epsilon() * max_abs;
  const size_t m_o = m / 2;
  const size_t m_e = (m + 1) / 2;
  const size_t n_o = n / 2;
  const size_t n_e = (n + 1) / 2;

  auto at = [&](size_t i, size_t j) -> real_t { return a_ptr[i + j * m]; };

  // 1. Check row even-odd symmetry (e.g., transposed symmetric eigvecs).
  {
    bool ok = true;
    Array<int> ev;
    Array<int> od;
    ev.Reserve(static_cast<int>(m_e));
    od.Reserve(static_cast<int>(m_o));
    for (size_t i = 0; i < m && ok; ++i) {
      bool is_even = true;
      bool is_odd = (n % 2 == 0) || (std::abs(at(i, n_o)) <= tol);
      for (size_t j = 0; j < n_o; ++j) {
        const real_t a = at(i, j);
        const real_t b = at(i, n - 1 - j);
        if (std::abs(a - b) > tol) {
          is_even = false;
        }
        if (std::abs(a + b) > tol) {
          is_odd = false;
        }
        if (!is_even && !is_odd) {
          break;
        }
      }
      if (is_even) {
        ev.Append(static_cast<int>(i));
      } else if (is_odd) {
        od.Append(static_cast<int>(i));
      } else {
        ok = false;
      }
    }
    if (ok) {
      eo.type = SymmetryType::RowEvenOdd;
      eo.even_idx.Swap(ev);
      eo.odd_idx.Swap(od);
      const int pe_i = eo.even_idx.Size();
      const int po_i = eo.odd_idx.Size();
      const size_t pe = static_cast<size_t>(pe_i);
      const size_t po = static_cast<size_t>(po_i);
      if (pe > 0) {
        eo.a_even.SetSize(pe_i, static_cast<int>(n_e));
        real_t *dst = eo.a_even.HostWrite();
        for (size_t j = 0; j < n_e; ++j) {
          for (int r = 0; r < pe_i; ++r) {
            const size_t row = static_cast<size_t>(eo.even_idx[r]);
            dst[static_cast<size_t>(r) + j * pe] = at(row, j);
          }
        }
      }
      if (po > 0) {
        eo.a_odd.SetSize(po_i, static_cast<int>(n_o));
        real_t *dst = eo.a_odd.HostWrite();
        for (size_t j = 0; j < n_o; ++j) {
          for (int r = 0; r < po_i; ++r) {
            const size_t row = static_cast<size_t>(eo.odd_idx[r]);
            dst[static_cast<size_t>(r) + j * po] = at(row, j);
          }
        }
      }
      return;
    }
  }

  // 2. Check column even-odd symmetry (e.g., symmetric eigenvectors).
  {
    bool ok = true;
    Array<int> ev;
    Array<int> od;
    ev.Reserve(static_cast<int>(n_e));
    od.Reserve(static_cast<int>(n_o));
    for (size_t j = 0; j < n && ok; ++j) {
      bool is_even = true;
      bool is_odd = (m % 2 == 0) || (std::abs(at(m_o, j)) <= tol);
      for (size_t i = 0; i < m_o; ++i) {
        const real_t a = at(i, j);
        const real_t b = at(m - 1 - i, j);
        if (std::abs(a - b) > tol) {
          is_even = false;
        }
        if (std::abs(a + b) > tol) {
          is_odd = false;
        }
        if (!is_even && !is_odd) {
          break;
        }
      }
      if (is_even) {
        ev.Append(static_cast<int>(j));
      } else if (is_odd) {
        od.Append(static_cast<int>(j));
      } else {
        ok = false;
      }
    }
    if (ok) {
      eo.type = SymmetryType::ColEvenOdd;
      eo.even_idx.Swap(ev);
      eo.odd_idx.Swap(od);
      const int qe_i = eo.even_idx.Size();
      const int qo_i = eo.odd_idx.Size();
      if (qe_i > 0) {
        eo.a_even.SetSize(static_cast<int>(m_e), qe_i);
        real_t *dst = eo.a_even.HostWrite();
        for (int c = 0; c < qe_i; ++c) {
          const size_t col = static_cast<size_t>(eo.even_idx[c]);
          const size_t cs = static_cast<size_t>(c);
          for (size_t i = 0; i < m_e; ++i) {
            dst[i + cs * m_e] = at(i, col);
          }
        }
      }
      if (qo_i > 0) {
        eo.a_odd.SetSize(static_cast<int>(m_o), qo_i);
        real_t *dst = eo.a_odd.HostWrite();
        for (int c = 0; c < qo_i; ++c) {
          const size_t col = static_cast<size_t>(eo.odd_idx[c]);
          const size_t cs = static_cast<size_t>(c);
          for (size_t i = 0; i < m_o; ++i) {
            dst[i + cs * m_o] = at(i, col);
          }
        }
      }
      return;
    }
  }

  // 3. Check centrosymmetry: A(m - 1 - i, n - 1 - j) == A(i, j).
  {
    bool ok = true;
    for (size_t j = 0; j < n && ok; ++j) {
      for (size_t i = 0; i < m_e; ++i) {
        const real_t a = at(i, j);
        const real_t b = at(m - 1 - i, n - 1 - j);
        if (std::abs(a - b) > tol) {
          ok = false;
          break;
        }
      }
    }
    if (ok) {
      eo.type = SymmetryType::Centrosymmetric;
      eo.a_even.SetSize(static_cast<int>(m_e), static_cast<int>(n_e));
      eo.a_odd.SetSize(static_cast<int>(m_o), static_cast<int>(n_o));
      real_t *ae = eo.a_even.HostWrite();
      real_t *ao = eo.a_odd.HostWrite();
      for (size_t j = 0; j < n_o; ++j) {
        for (size_t i = 0; i < m_e; ++i) {
          ae[i + j * m_e] = real_t(0.5) * (at(i, j) + at(i, n - 1 - j));
        }
        for (size_t i = 0; i < m_o; ++i) {
          ao[i + j * m_o] = real_t(0.5) * (at(i, j) - at(i, n - 1 - j));
        }
      }
      if (n % 2 == 1) {
        for (size_t i = 0; i < m_e; ++i) {
          ae[i + n_o * m_e] = at(i, n_o);
        }
      }
    }
  }
}

void KroneckerProductOperatorBase::ComputeEvenOddScratch(
    const ModeStep &st, const EvenOddFactor &eo, size_t &in_size,
    size_t &out_size) {
  if (eo.type == SymmetryType::None) {
    in_size = 0;
    out_size = 0;
    return;
  }

  if (st.L == 1) {
    const size_t max_rc = std::min(st.R, kEvenOddRChunk);
    in_size = CheckedMulSize(st.n, max_rc);
    out_size = CheckedMulSize(st.m, max_rc);
  } else {
    in_size = CheckedMulSize(st.L, st.n);
    out_size = CheckedMulSize(st.L, st.m);
  }
}

void KroneckerProductOperatorBase::ApplyMode(const ModeStep &st,
                                             const FactorMatrix &mat,
                                             const EvenOddFactor &eo,
                                             const real_t *in_ptr,
                                             real_t *out_ptr, Vector &eo_in_buf,
                                             Vector &eo_out_buf) const {
  if (const auto *bm = std::get_if<BandMatrix>(&mat)) {
    ContractBand(st.L, st.R, st.m, st.n,
                 static_cast<size_t>(bm->GetBandWidth()), bm->HostRead(),
                 in_ptr, out_ptr);
    return;
  }

  const auto &dm = std::get<DenseMatrix>(mat);
  if (use_even_odd && eo.type != SymmetryType::None) {
    ApplyEvenOdd(st.L, st.R, st.m, st.n, eo, in_ptr, out_ptr, eo_in_buf,
                 eo_out_buf);
  } else {
    ContractDense(st.L, st.R, st.m, st.n, dm.HostRead(), in_ptr, out_ptr);
  }
}

bool KroneckerProductOperatorBase::ShouldUseBLAS(size_t L, size_t R, size_t m,
                                                 size_t n) const {
#ifdef MFEM_USE_LAPACK
  const size_t max_int = static_cast<size_t>(std::numeric_limits<int>::max());
  if (L > max_int || R > max_int || m > max_int || n > max_int) {
    return false;
  }
  if (backend == ContractionBackend::BLAS) {
    return true;
  }
  if (backend == ContractionBackend::BlockedCPP) {
    return false;
  }
  // Auto: use BLAS when a single GEMM amortizes call/packing overhead.
  const size_t gm = (L == 1) ? m : L;
  const size_t gn = (L == 1) ? R : m;
  const size_t gk = n;
  constexpr size_t kMinSide = 8;
  constexpr size_t kMinWork = 4096;
  if (gm < kMinSide || gn < kMinSide || gk < kMinSide) {
    return false;
  }
  // Overflow-safe check for gm * gn * gk >= kMinWork.
  const size_t rem1 = (kMinWork + gm - 1) / gm;
  const size_t rem2 = (rem1 + gn - 1) / gn;
  return gk >= rem2;
#else
  MFEM_CONTRACT_VAR(L);
  MFEM_CONTRACT_VAR(R);
  MFEM_CONTRACT_VAR(m);
  MFEM_CONTRACT_VAR(n);
  return false;
#endif
}

void KroneckerProductOperatorBase::ContractDense(size_t L, size_t R, size_t m,
                                                 size_t n, const real_t *a_ptr,
                                                 const real_t *x_ptr,
                                                 real_t *y_ptr) const {
  if (ShouldUseBLAS(L, R, m, n)) {
    ContractBLAS(L, R, m, n, a_ptr, x_ptr, y_ptr);
  } else {
    ContractBlockedCPP(L, R, m, n, a_ptr, x_ptr, y_ptr);
  }
}

void KroneckerProductOperatorBase::CallGemm(char transa, char transb, int M,
                                            int N_col, int K, const real_t *A,
                                            int lda, const real_t *B, int ldb,
                                            real_t *C, int ldc) {
#ifdef MFEM_USE_LAPACK
  real_t alpha = real_t(1);
  real_t beta = real_t(0);
#ifdef MFEM_USE_SINGLE
  sgemm_(&transa, &transb, &M, &N_col, &K, &alpha, const_cast<float *>(A), &lda,
         const_cast<float *>(B), &ldb, &beta, C, &ldc);
#else
  dgemm_(&transa, &transb, &M, &N_col, &K, &alpha, const_cast<double *>(A),
         &lda, const_cast<double *>(B), &ldb, &beta, C, &ldc);
#endif
#else
  MFEM_CONTRACT_VAR(transa);
  MFEM_CONTRACT_VAR(transb);
  MFEM_CONTRACT_VAR(M);
  MFEM_CONTRACT_VAR(N_col);
  MFEM_CONTRACT_VAR(K);
  MFEM_CONTRACT_VAR(A);
  MFEM_CONTRACT_VAR(lda);
  MFEM_CONTRACT_VAR(B);
  MFEM_CONTRACT_VAR(ldb);
  MFEM_CONTRACT_VAR(C);
  MFEM_CONTRACT_VAR(ldc);
#endif
}

void KroneckerProductOperatorBase::ContractBLAS(size_t L, size_t R, size_t m,
                                                size_t n, const real_t *a_ptr,
                                                const real_t *x_ptr,
                                                real_t *y_ptr) {
  if (L == 1) {
    // Y(m x R) = A(m x n) * X(n x R)
    CallGemm('N', 'N', static_cast<int>(m), static_cast<int>(R),
             static_cast<int>(n), a_ptr, static_cast<int>(m), x_ptr,
             static_cast<int>(n), y_ptr, static_cast<int>(m));
    return;
  }

  // For each slice r: Y_r(L x m) = X_r(L x n) * A(m x n)^T
  const int Li = static_cast<int>(L);
  const int mi = static_cast<int>(m);
  const int ni = static_cast<int>(n);
  const size_t x_stride = L * n;
  const size_t y_stride = L * m;
  for (size_t r = 0; r < R; ++r) {
    CallGemm('N', 'T', Li, mi, ni, x_ptr + r * x_stride, Li, a_ptr, mi,
             y_ptr + r * y_stride, Li);
  }
}

void KroneckerProductOperatorBase::ContractBlockedCPP(size_t L, size_t R,
                                                      size_t m, size_t n,
                                                      const real_t *a_ptr,
                                                      const real_t *x_ptr,
                                                      real_t *y_ptr) {
  ContractBlockedCPPImpl(L, R, m, n, a_ptr, x_ptr, y_ptr);
}

void KroneckerProductOperatorBase::ContractBand(size_t L, size_t R, size_t m,
                                                size_t n, size_t bw,
                                                const real_t *a_ptr,
                                                const real_t *x_ptr,
                                                real_t *y_ptr) {
  ContractBandImpl(L, R, m, n, bw, a_ptr, x_ptr, y_ptr);
}

void KroneckerProductOperatorBase::ApplyEvenOdd(
    size_t L, size_t R, size_t m, size_t n, const EvenOddFactor &eo,
    const real_t *x_ptr, real_t *y_ptr, Vector &eo_in_buf,
    Vector &eo_out_buf) const {
  const size_t m_o = m / 2;
  const size_t m_e = (m + 1) / 2;
  const size_t n_o = n / 2;
  const size_t n_e = (n + 1) / 2;

  if (L == 1) {
    const size_t max_rc = std::min(R, kEvenOddRChunk);
    MFEM_ASSERT(static_cast<size_t>(eo_in_buf.Size()) >= n * max_rc,
                "Even-odd input scratch buffer too small.");
    MFEM_ASSERT(static_cast<size_t>(eo_out_buf.Size()) >= m * max_rc,
                "Even-odd output scratch buffer too small.");

    real_t *in_buf = eo_in_buf.HostWrite();
    real_t *out_buf = eo_out_buf.HostWrite();

    for (size_t r0 = 0; r0 < R; r0 += kEvenOddRChunk) {
      const size_t rc = std::min(kEvenOddRChunk, R - r0);
      const real_t *xb = x_ptr + r0 * n;
      real_t *yb = y_ptr + r0 * m;

      if (eo.type == SymmetryType::RowEvenOdd) {
        const int pe_i = eo.even_idx.Size();
        const int po_i = eo.odd_idx.Size();
        const size_t pe = static_cast<size_t>(pe_i);
        const size_t po = static_cast<size_t>(po_i);
        real_t *xe = in_buf;
        real_t *xo = in_buf + n_e * rc;
        real_t *ye = out_buf;
        real_t *yo = out_buf + pe * rc;

        for (size_t c = 0; c < rc; ++c) {
          const real_t *xc = xb + c * n;
          real_t *xec = xe + c * n_e;
          real_t *xoc = xo + c * n_o;
          for (size_t j = 0; j < n_o; ++j) {
            const real_t a = xc[j];
            const real_t b = xc[n - 1 - j];
            xec[j] = a + b;
            xoc[j] = a - b;
          }
          if (n % 2 == 1) {
            xec[n_o] = xc[n_o];
          }
        }

        if (pe > 0) {
          ContractDense(1, rc, pe, n_e, eo.a_even.HostRead(), xe, ye);
        }
        if (po > 0) {
          ContractDense(1, rc, po, n_o, eo.a_odd.HostRead(), xo, yo);
        }

        for (size_t c = 0; c < rc; ++c) {
          real_t *yc = yb + c * m;
          const real_t *yec = ye + c * pe;
          const real_t *yoc = yo + c * po;
          for (int r = 0; r < pe_i; ++r) {
            yc[eo.even_idx[r]] = yec[r];
          }
          for (int r = 0; r < po_i; ++r) {
            yc[eo.odd_idx[r]] = yoc[r];
          }
        }
      } else if (eo.type == SymmetryType::ColEvenOdd) {
        const int qe_i = eo.even_idx.Size();
        const int qo_i = eo.odd_idx.Size();
        const size_t qe = static_cast<size_t>(qe_i);
        const size_t qo = static_cast<size_t>(qo_i);
        real_t *xe = in_buf;
        real_t *xo = in_buf + qe * rc;
        real_t *ye = out_buf;
        real_t *yo = out_buf + m_e * rc;

        for (size_t c = 0; c < rc; ++c) {
          const real_t *xc = xb + c * n;
          real_t *xec = xe + c * qe;
          real_t *xoc = xo + c * qo;
          for (int k = 0; k < qe_i; ++k) {
            xec[k] = xc[eo.even_idx[k]];
          }
          for (int k = 0; k < qo_i; ++k) {
            xoc[k] = xc[eo.odd_idx[k]];
          }
        }

        if (qe > 0) {
          ContractDense(1, rc, m_e, qe, eo.a_even.HostRead(), xe, ye);
        } else {
          std::fill_n(ye, m_e * rc, real_t(0));
        }
        if (qo > 0) {
          ContractDense(1, rc, m_o, qo, eo.a_odd.HostRead(), xo, yo);
        } else {
          std::fill_n(yo, m_o * rc, real_t(0));
        }

        for (size_t c = 0; c < rc; ++c) {
          real_t *yc = yb + c * m;
          const real_t *yec = ye + c * m_e;
          const real_t *yoc = yo + c * m_o;
          for (size_t i = 0; i < m_o; ++i) {
            const real_t e = yec[i];
            const real_t o = yoc[i];
            yc[i] = e + o;
            yc[m - 1 - i] = e - o;
          }
          if (m % 2 == 1) {
            yc[m_o] = yec[m_o];
          }
        }
      } else // Centrosymmetric
      {
        real_t *xe = in_buf;
        real_t *xo = in_buf + n_e * rc;
        real_t *ye = out_buf;
        real_t *yo = out_buf + m_e * rc;

        for (size_t c = 0; c < rc; ++c) {
          const real_t *xc = xb + c * n;
          real_t *xec = xe + c * n_e;
          real_t *xoc = xo + c * n_o;
          for (size_t j = 0; j < n_o; ++j) {
            const real_t a = xc[j];
            const real_t b = xc[n - 1 - j];
            xec[j] = a + b;
            xoc[j] = a - b;
          }
          if (n % 2 == 1) {
            xec[n_o] = xc[n_o];
          }
        }

        ContractDense(1, rc, m_e, n_e, eo.a_even.HostRead(), xe, ye);
        ContractDense(1, rc, m_o, n_o, eo.a_odd.HostRead(), xo, yo);

        for (size_t c = 0; c < rc; ++c) {
          real_t *yc = yb + c * m;
          const real_t *yec = ye + c * m_e;
          const real_t *yoc = yo + c * m_o;
          for (size_t i = 0; i < m_o; ++i) {
            const real_t e = yec[i];
            const real_t o = yoc[i];
            yc[i] = e + o;
            yc[m - 1 - i] = e - o;
          }
          if (m % 2 == 1) {
            yc[m_o] = yec[m_o];
          }
        }
      }
    }
    return;
  }

  // L > 1: process slice-by-slice to keep fold/unfold buffers cache-hot.
  MFEM_ASSERT(static_cast<size_t>(eo_in_buf.Size()) >= L * n,
              "Even-odd input scratch buffer too small.");
  MFEM_ASSERT(static_cast<size_t>(eo_out_buf.Size()) >= L * m,
              "Even-odd output scratch buffer too small.");

  real_t *in_buf = eo_in_buf.HostWrite();
  real_t *out_buf = eo_out_buf.HostWrite();
  const size_t x_stride = L * n;
  const size_t y_stride = L * m;

  for (size_t r = 0; r < R; ++r) {
    const real_t *xr = x_ptr + r * x_stride;
    real_t *yr = y_ptr + r * y_stride;

    if (eo.type == SymmetryType::RowEvenOdd) {
      const int pe_i = eo.even_idx.Size();
      const int po_i = eo.odd_idx.Size();
      const size_t pe = static_cast<size_t>(pe_i);
      const size_t po = static_cast<size_t>(po_i);
      real_t *xe = in_buf;
      real_t *xo = in_buf + L * n_e;
      real_t *ye = out_buf;
      real_t *yo = out_buf + L * pe;

      for (size_t j = 0; j < n_o; ++j) {
        const real_t *xa = xr + j * L;
        const real_t *xb = xr + (n - 1 - j) * L;
        real_t *xec = xe + j * L;
        real_t *xoc = xo + j * L;
        for (size_t l = 0; l < L; ++l) {
          xec[l] = xa[l] + xb[l];
          xoc[l] = xa[l] - xb[l];
        }
      }
      if (n % 2 == 1) {
        std::copy_n(xr + n_o * L, L, xe + n_o * L);
      }

      if (pe > 0) {
        ContractDense(L, 1, pe, n_e, eo.a_even.HostRead(), xe, ye);
      }
      if (po > 0) {
        ContractDense(L, 1, po, n_o, eo.a_odd.HostRead(), xo, yo);
      }

      for (int k = 0; k < pe_i; ++k) {
        const size_t dst_row = static_cast<size_t>(eo.even_idx[k]);
        std::copy_n(ye + static_cast<size_t>(k) * L, L, yr + dst_row * L);
      }
      for (int k = 0; k < po_i; ++k) {
        const size_t dst_row = static_cast<size_t>(eo.odd_idx[k]);
        std::copy_n(yo + static_cast<size_t>(k) * L, L, yr + dst_row * L);
      }
    } else if (eo.type == SymmetryType::ColEvenOdd) {
      const int qe_i = eo.even_idx.Size();
      const int qo_i = eo.odd_idx.Size();
      const size_t qe = static_cast<size_t>(qe_i);
      const size_t qo = static_cast<size_t>(qo_i);
      real_t *xe = in_buf;
      real_t *xo = in_buf + L * qe;
      real_t *ye = out_buf;
      real_t *yo = out_buf + L * m_e;

      for (int k = 0; k < qe_i; ++k) {
        const size_t src_col = static_cast<size_t>(eo.even_idx[k]);
        std::copy_n(xr + src_col * L, L, xe + static_cast<size_t>(k) * L);
      }
      for (int k = 0; k < qo_i; ++k) {
        const size_t src_col = static_cast<size_t>(eo.odd_idx[k]);
        std::copy_n(xr + src_col * L, L, xo + static_cast<size_t>(k) * L);
      }

      if (qe > 0) {
        ContractDense(L, 1, m_e, qe, eo.a_even.HostRead(), xe, ye);
      } else {
        std::fill_n(ye, L * m_e, real_t(0));
      }
      if (qo > 0) {
        ContractDense(L, 1, m_o, qo, eo.a_odd.HostRead(), xo, yo);
      } else {
        std::fill_n(yo, L * m_o, real_t(0));
      }

      for (size_t i = 0; i < m_o; ++i) {
        const real_t *yec = ye + i * L;
        const real_t *yoc = yo + i * L;
        real_t *ya = yr + i * L;
        real_t *yb = yr + (m - 1 - i) * L;
        for (size_t l = 0; l < L; ++l) {
          ya[l] = yec[l] + yoc[l];
          yb[l] = yec[l] - yoc[l];
        }
      }
      if (m % 2 == 1) {
        std::copy_n(ye + m_o * L, L, yr + m_o * L);
      }
    } else // Centrosymmetric
    {
      real_t *xe = in_buf;
      real_t *xo = in_buf + L * n_e;
      real_t *ye = out_buf;
      real_t *yo = out_buf + L * m_e;

      for (size_t j = 0; j < n_o; ++j) {
        const real_t *xa = xr + j * L;
        const real_t *xb = xr + (n - 1 - j) * L;
        real_t *xec = xe + j * L;
        real_t *xoc = xo + j * L;
        for (size_t l = 0; l < L; ++l) {
          xec[l] = xa[l] + xb[l];
          xoc[l] = xa[l] - xb[l];
        }
      }
      if (n % 2 == 1) {
        std::copy_n(xr + n_o * L, L, xe + n_o * L);
      }

      ContractDense(L, 1, m_e, n_e, eo.a_even.HostRead(), xe, ye);
      ContractDense(L, 1, m_o, n_o, eo.a_odd.HostRead(), xo, yo);

      for (size_t i = 0; i < m_o; ++i) {
        const real_t *yec = ye + i * L;
        const real_t *yoc = yo + i * L;
        real_t *ya = yr + i * L;
        real_t *yb = yr + (m - 1 - i) * L;
        for (size_t l = 0; l < L; ++l) {
          ya[l] = yec[l] + yoc[l];
          yb[l] = yec[l] - yoc[l];
        }
      }
      if (m % 2 == 1) {
        std::copy_n(ye + m_o * L, L, yr + m_o * L);
      }
    }
  }
}

} // namespace mfem

#undef MFEM_KRON_RESTRICT
