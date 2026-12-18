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

#ifndef MFEM_MATRIX
#define MFEM_MATRIX

#include "../general/array.hpp"
#include "../general/globals.hpp"
#include "operator.hpp"

namespace mfem
{

// Abstract data types matrix, inverse matrix

class MatrixInverse;

/// Abstract data type matrix
class Matrix : public Operator
{
   friend class MatrixInverse;
public:

   /// Creates a square matrix of size s.
   explicit Matrix(int s) : Operator(s) { }

   /// Creates a matrix of the given height and width.
   explicit Matrix(int h, int w) : Operator(h, w) { }

   /// Returns whether the matrix is a square matrix.
   bool IsSquare() const { return (height == width); }

   /// Returns reference to a_{ij}.
   virtual real_t &Elem(int i, int j) = 0;

   /// Returns constant reference to a_{ij}.
   virtual const real_t &Elem(int i, int j) const = 0;

   /// Returns a pointer to (an approximation) of the matrix inverse.
   virtual MatrixInverse *Inverse() const = 0;

   /// Finalizes the matrix initialization.
   virtual void Finalize(int) { }

   /** @brief Apply the matrix along the middle index of a 3-index tensor:
       Y(i,m,o) = sum_n A(m,n) X(i,n,o).

       The vector @a x holds the tensor X of size I x N x O and @a y holds the
       tensor Y of size I x M x O, where M x N is the size of the matrix. The
       first index varies fastest. This is the operation used to apply one
       factor of a Kronecker product, see KroneckerProductOperator.

       The default implementation calls Mult() once for every pair (i,o), on
       the host. Derived classes can override it with a faster kernel. */
   virtual void TensorMult(int I, int O, const Vector &x, Vector &y) const;

   /** @brief Apply the transposed matrix along the middle index of a 3-index
       tensor: Y(i,n,o) = sum_m A(m,n) X(i,m,o).

       The vector @a x holds the tensor X of size I x M x O and @a y holds the
       tensor Y of size I x N x O. The default implementation calls
       MultTranspose() once for every pair (i,o), on the host. */
   virtual void TensorMultTranspose(int I, int O, const Vector &x,
                                    Vector &y) const;

   /// Prints matrix to stream os.
   virtual void Print(std::ostream & os = mfem::out, int width_ = 4) const;

   /// Destroys matrix.
   virtual ~Matrix() { }
};


/// Abstract data type for matrix inverse
class MatrixInverse : public Solver
{
public:
   MatrixInverse() { }

   /// Creates approximation of the inverse of square matrix
   MatrixInverse(const Matrix &mat)
      : Solver(mat.height, mat.width) { }

   /// Compute the determinant
   virtual real_t Det() const
   {
      mfem_error("MatrixInverse::Det not implemented");
      return 0.0;
   }
};

/// Abstract data type for sparse matrices
class AbstractSparseMatrix : public Matrix
{
public:
   /// Creates a square matrix of the given size.
   explicit AbstractSparseMatrix(int s = 0) : Matrix(s) { }

   /// Creates a matrix of the given height and width.
   explicit AbstractSparseMatrix(int h, int w) : Matrix(h, w) { }

   /// Returns the number of non-zeros in a matrix
   virtual int NumNonZeroElems() const = 0;

   /// Gets the columns indexes and values for row *row*.
   /** Returns:
       - 0 if @a cols and @a srow are copies of the values in the matrix.
       - 1 if @a cols and @a srow are views of the values in the matrix. */
   virtual int GetRow(const int row, Array<int> &cols, Vector &srow) const = 0;

   /** @brief If the matrix is square, this method will place 1 on the diagonal
       (i,i) if row i has "almost" zero l1-norm.

       If entry (i,i) does not belong to the sparsity pattern of A, then an
       error will occur. */
   virtual void EliminateZeroRows(const real_t threshold = 1e-12) = 0;

   /// Matrix-Vector Multiplication y = A*x
   void Mult(const Vector &x, Vector &y) const override = 0;
   /// Matrix-Vector Multiplication y = y + val*A*x
   void AddMult(const Vector &x, Vector &y,
                const real_t val = 1.) const override = 0;
   /// MatrixTranspose-Vector Multiplication y = A'*x
   void MultTranspose(const Vector &x, Vector &y) const override = 0;
   /// MatrixTranspose-Vector Multiplication y = y + val*A'*x
   void AddMultTranspose(const Vector &x, Vector &y,
                         const real_t val = 1.) const override = 0;

   /// Destroys AbstractSparseMatrix.
   virtual ~AbstractSparseMatrix() { }
};

}

#endif
