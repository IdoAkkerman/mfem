#include "config/config.hpp"
#include "general/error.hpp"
#include "linalg/densemat.hpp"
#include "linalg/operator.hpp"
#include "linalg/kronecker.hpp"
#include <algorithm>
#include <assert.h>
#include <cstdio>
#include <numeric>
#include <type_traits>
#include <variant>


namespace mfem
{

// Move to ttensor.cpp?
void KroneckerProductOperatorBase::TensorModeProduct(const Vector &X,
                                                     const FactorMatrix &D,
                                                     Vector &Out,
                                                     const size_t outer_size,
                                                     const size_t inner_size) const
{
   const size_t mode_height =
   std::visit([](const auto &m) { return m.Height(); }, D);
   const size_t mode_width =
   std::visit([](const auto &m) { return m.Width(); }, D);
   if (const auto D_dense = std::get_if<DenseMatrix>(&D))
   {
      for (size_t l = 0; l < outer_size; ++l)
      {
         for (size_t r = 0; r < inner_size; ++r)
         {
            for (size_t m = 0; m < mode_height; ++m)
            {
               real_t acc{0};
               for (size_t n = 0; n < mode_width; ++n)
               {
                  acc += D_dense->Elem(m, n) *
                         X.Elem(r + inner_size * mode_width * l + inner_size * n);
               }
               Out.Elem(r + inner_size * mode_height * l + inner_size * m) = acc;
            }
         }
      }
      return;
   }
   const auto &D_band = std::get<BandMatrix>(D);
   const size_t mode_bandwidth = D_band.GetBandWidth();
   for (size_t l = 0; l < outer_size; ++l)
   {
      for (size_t r = 0; r < inner_size; ++r)
      {
         for (size_t m = 0; m < mode_height; ++m)
         {
            real_t acc{0};
            for (size_t n = m > mode_bandwidth ? m - mode_bandwidth : 0;
                 n < std::min(m + mode_bandwidth + 1, mode_width); ++n)
            {
               acc += D_band.Elem(m, n) *
                      X.Elem(r + inner_size * mode_width * l + inner_size * n);
            }
            Out.Elem(r + inner_size * mode_height * l + inner_size * m) = acc;
         }
      }
   }
}
}
