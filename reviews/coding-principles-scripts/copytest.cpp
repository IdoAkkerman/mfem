#include "mfem.hpp"
using namespace mfem;
// Each function only needs to compile: it shows that the implicit copy exists.
void f1(TripleProductOperator &a) { TripleProductOperator b(a); }
void f2(NonlinearForm &a) { NonlinearForm b(a); }
void f3(DenseMatrixInverse &a) { DenseMatrixInverse b(a); }
void f5(FiniteElementCollection *a) { H1_FECollection *h = dynamic_cast<H1_FECollection*>(a); H1_FECollection c(*h); }
void f6(ProductOperator &a) { ProductOperator b(a); }
void f7(TransposeOperator &a) { TransposeOperator b(a); }
void f8(Operator &a, Operator &b) { a = b; } // slicing assignment allowed
