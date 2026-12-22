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

#ifndef MFEM_NONLINEARFORM
#define MFEM_NONLINEARFORM

#include "../config/config.hpp"
#include "nonlininteg.hpp"
#include "nonlinearform_ext.hpp"
#include "bilinearform.hpp"
#include "gridfunc.hpp"

namespace mfem
{

class NonlinearForm : public Operator
{
protected:
   /// The assembly level.
   AssemblyLevel assembly;

   /// Extension for supporting different AssemblyLevel%s
   /** For nonlinear operators, the "matrix" assembly levels usually do not make
       sense, so only PARTIAL and NONE (matrix-free) are supported. */
   NonlinearFormExtension *ext; // owned

   /// FE space on which the form lives.
   FiniteElementSpace *fes; // not owned

   /** @brief Indicates the NonlinearFormIntegrator%s stored in #dnfi, #bnfi,
       #fnfi, and #bfnfi are not owned by this NonlinearForm. */
   bool extern_bfs;

   /// Set of Domain Integrators to be assembled (added).
   Array<NonlinearFormIntegrator*> dnfi; // owned
   Array<Array<int>*>              dnfi_marker; // not owned

   /// Set of Boundary Integrators to be assembled (added).
   Array<NonlinearFormIntegrator*> bnfi; // owned
   Array<Array<int>*> bnfi_marker; // not owned

   /// Set of interior face Integrators to be assembled (added).
   Array<NonlinearFormIntegrator*> fnfi; // owned

   /// Set of boundary face Integrators to be assembled (added).
   Array<NonlinearFormIntegrator*> bfnfi; // owned
   Array<Array<int>*>              bfnfi_marker; // not owned

   mutable SparseMatrix *Grad, *cGrad; // owned
   /// Gradient Operator when not assembled as a matrix.
   mutable OperatorHandle hGrad; // has internal ownership flag

   /// A list of all essential true dofs
   Array<int> ess_tdof_list;

   /// Counter for updates propagated from the FiniteElementSpace.
   long sequence;

   /// Auxiliary Vector%s
   mutable Vector aux1, aux2;

   /// Pointer to the prolongation matrix of fes, may be NULL.
   const Operator *P; // not owned
   /// The result of dynamic-casting P to SparseMatrix pointer.
   const SparseMatrix *cP; // not owned

   bool Serial() const { return (!P || cP); }
   const Vector &Prolongate(const Vector &x) const;

public:
   /// Construct a NonlinearForm on the given FiniteElementSpace, @a f.
   /** As an Operator, the NonlinearForm has input and output size equal to the
       number of true degrees of freedom, i.e. f->GetTrueVSize(). */
   NonlinearForm(FiniteElementSpace *f)
      : Operator(f->GetTrueVSize()), assembly(AssemblyLevel::LEGACY),
        ext(NULL), fes(f), extern_bfs(0), Grad(NULL), cGrad(NULL),
        sequence(f->GetSequence()), P(f->GetProlongationMatrix()),
        cP(dynamic_cast<const SparseMatrix*>(P))
   { }

   /// Set the desired assembly level. The default is AssemblyLevel::LEGACY.
   /** For nonlinear operators, the "matrix" assembly levels usually do not make
       sense, so only LEGACY, NONE (matrix-free) and PARTIAL are supported.

       Currently, AssemblyLevel::LEGACY uses the standard nonlinear action
       methods like AssembleElementVector of the NonlinearFormIntegrator class
       which work only on CPU and do not utilize features such as fast
       tensor-product basis evaluations. In this mode, the gradient operator is
       constructed as a SparseMatrix (or, in parallel, format such as
       HypreParMatrix).

       When using AssemblyLevel::PARTIAL, the action is performed using methods
       like AddMultPA of the NonlinearFormIntegrator class which typically
       support both CPU and GPU backends and utilize features such as fast
       tensor-product basis evaluations. In this mode, the gradient operator
       also uses partial assembly with support for CPU and GPU backends.

       When using AssemblyLevel::NONE, the action is performed using methods
       like AddMultMF of the NonlinearFormIntegrator class which typically
       support both CPU and GPU backends and utilize features such as fast
       tensor-product basis evaluations. In this mode, the gradient operator
       is currently not supported.

       This method must be called before "assembly" with Setup(). */
   void SetAssemblyLevel(AssemblyLevel assembly_level);

   FiniteElementSpace *FESpace() { return fes; }
   const FiniteElementSpace *FESpace() const { return fes; }

   /// Adds new Domain Integrator.
   void AddDomainIntegrator(NonlinearFormIntegrator *nlfi)
   { dnfi.Append(nlfi); dnfi_marker.Append(NULL); }

   /// Adds new Domain Integrator, restricted to specific attributes.
   void AddDomainIntegrator(NonlinearFormIntegrator *nlfi,
                            Array<int> &elem_marker)
   { dnfi.Append(nlfi); dnfi_marker.Append(&elem_marker); }

   /// Access all integrators added with AddDomainIntegrator().
   Array<NonlinearFormIntegrator*> *GetDNFI() { return &dnfi; }
   const Array<NonlinearFormIntegrator*> *GetDNFI() const { return &dnfi; }

   /// Adds new Boundary Integrator.
   void AddBoundaryIntegrator(NonlinearFormIntegrator *nlfi)
   { bnfi.Append(nlfi); bnfi_marker.Append(NULL); }

   /// Adds new Boundary Integrator, restricted to specific attributes.
   void AddBoundaryIntegrator(NonlinearFormIntegrator *nlfi,
                              Array<int> &elem_marker)
   { bnfi.Append(nlfi); bnfi_marker.Append(&elem_marker); }

   /// Access all integrators added with AddBoundaryIntegrator().
   Array<NonlinearFormIntegrator*> *GetBNFI() { return &bnfi; }
   const Array<NonlinearFormIntegrator*> *GetBNFI() const { return &bnfi; }

   /// Adds new Interior Face Integrator.
   void AddInteriorFaceIntegrator(NonlinearFormIntegrator *nlfi)
   { fnfi.Append(nlfi); }

   /** @brief Access all interior face integrators added with
       AddInteriorFaceIntegrator(). */
   const Array<NonlinearFormIntegrator*> &GetInteriorFaceIntegrators() const
   { return fnfi; }

   /// Adds new Boundary Face Integrator.
   void AddBdrFaceIntegrator(NonlinearFormIntegrator *nlfi)
   { bfnfi.Append(nlfi); bfnfi_marker.Append(NULL); }

   /** @brief Adds new Boundary Face Integrator, restricted to specific boundary
       attributes. */
   void AddBdrFaceIntegrator(NonlinearFormIntegrator *nfi,
                             Array<int> &bdr_marker)
   { bfnfi.Append(nfi); bfnfi_marker.Append(&bdr_marker); }

   /** @brief Access all boundary face integrators added with
       AddBdrFaceIntegrator(). */
   const Array<NonlinearFormIntegrator*> &GetBdrFaceIntegrators() const
   { return bfnfi; }

   /// Specify essential boundary conditions.
   /** This method calls FiniteElementSpace::GetEssentialTrueDofs() and stores
       the result internally for use by other methods. If the @a rhs pointer is
       not NULL, its essential true dofs will be set to zero. This makes it
       "compatible" with the output vectors from the Mult() method which also
       have zero entries at the essential true dofs. */
   void SetEssentialBC(const Array<int> &bdr_attr_is_ess, Vector *rhs = NULL);

   /// Specify essential boundary conditions.
   /** Use either SetEssentialBC() or SetEssentialTrueDofs() if possible. */
   void SetEssentialVDofs(const Array<int> &ess_vdofs_list);

   /// Specify essential boundary conditions.
   void SetEssentialTrueDofs(const Array<int> &ess_tdof_list_)
   { ess_tdof_list_.Copy(this->ess_tdof_list); }

   /// Return a (read-only) list of all essential true dofs.
   const Array<int> &GetEssentialTrueDofs() const { return ess_tdof_list; }

   /// Compute the energy corresponding to the state @a x.
   /** In general, @a x may have non-homogeneous essential boundary values.

       The state @a x must be a "GridFunction size" vector, i.e. its size must
       be fes->GetVSize(). */
   real_t GetGridFunctionEnergy(const Vector &x) const;

   /// Compute the energy corresponding to the state @a x.
   /** In general, @a x may have non-homogeneous essential boundary values.

       The state @a x must be a true-dof vector. */
   virtual real_t GetEnergy(const Vector &x) const
   { return GetGridFunctionEnergy(Prolongate(x)); }

   /// Evaluate the action of the NonlinearForm.
   /** The input essential dofs in @a x will, generally, be non-zero. However,
       the output essential dofs in @a y will always be set to zero.

       Both the input and the output vectors, @a x and @a y, must be true-dof
       vectors, i.e. their size must be fes->GetTrueVSize(). */
   void Mult(const Vector &x, Vector &y) const override;

   /** @brief Compute the integrated residual (flux) at the true-dof rate
       @a dx over each boundary attribute and vector component. */
   /** The entry flux(b, c) is the sum of the residual over the essential
       true dofs of boundary attribute b+1 and vector component c. The
       default implementation does nothing. */
   virtual void ConservativeFlux(const Vector &dx, DenseMatrix &flux) { }

   /** @brief Compute the gradient Operator of the NonlinearForm corresponding
       to the state @a x. */
   /** Any previously specified essential boundary conditions will be
       automatically imposed on the gradient operator.

       The returned object is valid until the next call to this method or the
       destruction of this object.

       In general, @a x may have non-homogeneous essential boundary values.

       The state @a x must be a true-dof vector. */
   Operator &GetGradient(const Vector &x) const override { return GetGradient(x, true); }

   /** @brief Compute the gradient Operator of the NonlinearForm corresponding
       to the state @a x with optional finalization and elimintaion. */
   /** @see GetGradient(const Vector &) */
   virtual Operator &GetGradient(const Vector &x, bool finalize) const;

   /// Update the NonlinearForm to propagate updates of the associated FE space.
   /** After calling this method, the essential boundary conditions need to be
       set again. */
   virtual void Update();

   /** @brief Setup the NonlinearForm: based on the current AssemblyLevel and
       the current mesh, optionally, precompute and store data that will be
       reused in subsequent call to Mult(). */
   /** Typically, this method has to be called before Mult() when using
       AssemblyLevel::PARTIAL, after calling Update(), or after modifying the
       mesh coordinates. */
   virtual void Setup();

   /// Get the finite element space prolongation matrix
   const Operator *GetProlongation() const override { return P; }
   /// Get the finite element space restriction matrix
   const Operator *GetRestriction() const override
   { return fes->GetRestrictionMatrix(); }

   /// Indicate that integrators are not owned by the NonlinearForm
   void UseExternalIntegrators() { extern_bfs = 1; }

   /** @brief Destroy the NonlinearForm including the owned
       NonlinearFormIntegrator%s and gradient Operator. */
   virtual ~NonlinearForm();
};


/** @brief A class representing a general block nonlinear operator defined on
    the Cartesian product of multiple FiniteElementSpace%s. */
class BlockNonlinearForm : public Operator
{
protected:
   /// FE spaces on which the form lives.
   Array<FiniteElementSpace*> fes;

   /// Set of Domain Integrators to be assembled (added).
   Array<BlockNonlinearFormIntegrator*> dnfi;
   Array<Array<int>*>                   dnfi_marker;

   /// Set of Boundary Integrators to be assembled (added).
   Array<BlockNonlinearFormIntegrator*> bnfi;
   Array<Array<int>*> bnfi_marker;

   /// Set of interior face Integrators to be assembled (added).
   Array<BlockNonlinearFormIntegrator*> fnfi;

   /// Set of Boundary Face Integrators to be assembled (added).
   Array<BlockNonlinearFormIntegrator*> bfnfi;
   Array<Array<int>*>                   bfnfi_marker;

   /** Auxiliary block-vectors for wrapping input and output vectors or holding
       GridFunction-like block-vector data (e.g. in parallel). */
   mutable BlockVector xs, ys;

   mutable Array2D<SparseMatrix*> Grads, cGrads;
   mutable BlockOperator *BlockGrad;

   // A list of the offsets
   Array<int> block_offsets;
   Array<int> block_trueOffsets;

   // Array of Arrays of tdofs for each space in 'fes'
   Array<Array<int> *> ess_tdofs;

   /// Array of pointers to the prolongation matrix of fes, may be NULL
   Array<const Operator *> P;

   /// Array of results of dynamic-casting P to SparseMatrix pointer
   Array<const SparseMatrix *> cP;

   /// Indicator if the Operator is part of a parallel run
   bool is_serial = true;

   /// Indicator if the Operator needs prolongation on assembly
   bool needs_prolongation = false;

   mutable BlockVector aux1, aux2;

   const BlockVector &Prolongate(const BlockVector &bx) const;

   /// Specialized version of GetEnergy() for BlockVectors
   real_t GetEnergyBlocked(const BlockVector &bx) const;

   /// Specialized version of Mult() for BlockVector%s
   /// Block L-Vector to Block L-Vector
   void MultBlocked(const BlockVector &bx, BlockVector &by) const;

   /// Specialized version of GetGradient() for BlockVector
   void ComputeGradientBlocked(const BlockVector &bx, bool finalize = true) const;

public:
   /// Construct an empty BlockNonlinearForm. Initialize with SetSpaces().
   BlockNonlinearForm();

   /// Construct a BlockNonlinearForm on the given set of FiniteElementSpace%s.
   BlockNonlinearForm(Array<FiniteElementSpace *> &f);

   /// Return the @a k-th FE space of the BlockNonlinearForm.
   FiniteElementSpace *FESpace(int k) { return fes[k]; }
   /// Return the @a k-th FE space of the BlockNonlinearForm (const version).
   const FiniteElementSpace *FESpace(int k) const { return fes[k]; }

   /// (Re)initialize the BlockNonlinearForm.
   /** After a call to SetSpaces(), the essential b.c. must be set again. */
   void SetSpaces(Array<FiniteElementSpace *> &f);

   /// Return the regular dof offsets.
   const Array<int> &GetBlockOffsets() const { return block_offsets; }
   /// Return the true-dof offsets.
   const Array<int> &GetBlockTrueOffsets() const { return block_trueOffsets; }

   /// Adds new Domain Integrator.
   void AddDomainIntegrator(BlockNonlinearFormIntegrator *nlfi)
   { dnfi.Append(nlfi); dnfi_marker.Append(NULL); }

   /// Adds new Domain Integrator, restricted to specific attributes.
   void AddDomainIntegrator(BlockNonlinearFormIntegrator *nlfi,
                            Array<int> &elem_marker)
   { dnfi.Append(nlfi); dnfi_marker.Append(&elem_marker); }

   /// Adds new Boundary Integrator.
   void AddBoundaryIntegrator(BlockNonlinearFormIntegrator *nlfi)
   { bnfi.Append(nlfi); bnfi_marker.Append(NULL); }

   /// Adds new Boundary Integrator, restricted to specific attributes.
   void AddBoundaryIntegrator(BlockNonlinearFormIntegrator *nlfi,
                              Array<int> &elem_marker)
   { bnfi.Append(nlfi); bnfi_marker.Append(&elem_marker); }

   /// Adds new Interior Face Integrator.
   void AddInteriorFaceIntegrator(BlockNonlinearFormIntegrator *nlfi)
   { fnfi.Append(nlfi); }

   /// Adds new Boundary Face Integrator.
   void AddBdrFaceIntegrator(BlockNonlinearFormIntegrator *nlfi)
   { bfnfi.Append(nlfi); bfnfi_marker.Append(NULL); }

   /** @brief Adds new Boundary Face Integrator, restricted to specific boundary
       attributes. */
   void AddBdrFaceIntegrator(BlockNonlinearFormIntegrator *nlfi,
                             Array<int> &bdr_marker)
   { bfnfi.Append(nlfi); bfnfi_marker.Append(&bdr_marker); }

   /** @brief Set essential boundary conditions to each finite element space
       using boundary attribute markers.

       This method calls `FiniteElementSpace::GetEssentialTrueDofs()` for each
       space and stores ess_tdof_lists internally.

       If `rhs` vectors are non-null, the entries corresponding to these
       essential DoFs are set to zero. This ensures compatibility with the
       output of the `Mult()` method, which also zeroes out these entries.

       @param[in] bdr_attr_is_ess A list of boundary attribute markers for each
       space.
       @param[in,out] rhs         An array of optional right-hand side vectors.
       If a vector at `rhs[i]` is non-null, its essential DoFs will be set
       to zero. */
   virtual void SetEssentialBC(const Array<Array<int>*> &bdr_attr_is_ess,
                               Array<Vector*> &rhs);

   /** @brief Set essential boundary conditions to each finite element space
       using essential true dof lists.

       This method stores a copy of the provided essential true dof lists.

       If `rhs` vectors are non-null, the entries corresponding to these
       essential DoFs are set to zero. This ensures compatibility with the
       output of the `Mult()` method, which also zeroes out these entries.

       @param[in] ess_tdof_list A list of essential true dofs for each space.
       @param[in,out] rhs       An array of optional right-hand side vectors.
       If a vector at `rhs[i]` is non-null, its essential DoFs will be set
       to zero. */
   virtual void SetEssentialTrueDofs(const Array<Array<int>*> &ess_tdof_list,
                                     Array<Vector*> &rhs);

   virtual real_t GetEnergy(const Vector &x) const;

   /// Method is only called in serial, the parallel version calls MultBlocked
   /// directly.
   void Mult(const Vector &x, Vector &y) const override;

   /// See NonlinearForm::ConservativeFlux(). The default does nothing.
   virtual void ConservativeFlux(const Vector &dx, DenseMatrix &flux) { }

   /// Method is only called in serial, the parallel version calls
   /// GetGradientBlocked directly.
   Operator &GetGradient(const Vector &x) const override;

   /// Destructor.
   virtual ~BlockNonlinearForm();
};

/** @brief Compute the lumped boundary mass m_A = ∫_Γ N_A of the space
    @a fes over the boundary attributes marked in @a bdr_marker. */
/** The result @a mass is a true-dof vector of size fes.GetTrueVSize(), zero
    at the dofs that are not on the marked boundary. For a vector space every
    component gets the same scalar mass. In parallel the result holds the
    global sums at the true dofs owned by each rank, and the call is
    collective. */
void LumpedBoundaryMass(FiniteElementSpace &fes, const Array<int> &bdr_marker,
                        Vector &mass);

/** @brief A nonlinear form for implicit time stepping, whose unknown is the
    rate dx of the state x = x0 + dt*dx. */
/** The TimeDepNonlinearFormIntegrator%s are evaluated at the state
    x0 + dt*dx and the rate dx, where x0 is set with SetInitialSolution() and
    dt with SetTimeStep(). GetGradient() returns the derivative with respect
    to the rate. Only the time-dependent integrators are used: integrators
    added with the NonlinearForm methods, e.g. AddDomainIntegrator(), are
    ignored. */
class TimeDepNonlinearForm : public NonlinearForm
{
protected:

   /// Set of Time dependent Domain Integrators to be assembled (added).
   Array<TimeDepNonlinearFormIntegrator*> tdnfi; // owned
   Array<Array<int>*>              tdnfi_marker; // not owned

   /// Set of Time dependent Boundary Integrators to be assembled (added).
   Array<TimeDepNonlinearFormIntegrator*> tbnfi; // owned
   Array<Array<int>*> tbnfi_marker; // not owned

   /// Set of Time dependent Interior face Integrators to be assembled (added).
   Array<TimeDepNonlinearFormIntegrator*> tfnfi; // owned

   /// Set of Time dependent Boundary face Integrators to be assembled (added).
   Array<TimeDepNonlinearFormIntegrator*> tbfnfi; // owned
   Array<Array<int>*>              tbfnfi_marker; // not owned

   /// Initial state (L-vector), see SetInitialSolution().
   Vector x0;
   /// Time step and time, see SetTimeAndStep().
   real_t dt = 0.0, t = 0.0;

   /// Current state x0 + dt*dx (L-vector).
   mutable Vector x;

   /// libCEED evaluation of the domain integrators, see UseCeed().
   bool use_ceed = false;
   /// One entry per domain integrator: its libCEED operator, or NULL.
   mutable Array<ceed::TimeDepOperator *> ceed_ops;
   mutable bool ceed_ready = false;
   /// Matrix-free gradient used with libCEED, see GetGradient().
   mutable Operator *ceed_grad = nullptr;

   /// Build the libCEED operators (once), see UseCeed().
   void SetupCeed() const;
   /// True if domain integrator @a k is evaluated with libCEED.
   bool CeedHandles(int k) const
   { return k < ceed_ops.Size() && ceed_ops[k] != nullptr; }
   /// True if any integrator is evaluated on the CPU (element loops).
   bool HasCpuIntegrators() const;
   /** Build the matrix-free gradient at the true-dof rate @a tdx, with the
       prolongation @a prol (NULL: identity). */
   Operator &CeedGradient(const Vector &tdx, const Operator *prol) const;

public:
   /// Construct a TimeDepNonlinearForm on the given FiniteElementSpace, @a f.
   /** As an Operator, the TimeDepNonlinearForm has input and output size equal to the
       number of true degrees of freedom, i.e. f->GetTrueVSize(). */
   TimeDepNonlinearForm(FiniteElementSpace *f)
      : NonlinearForm(f)
   { }

   /// Set the time @a t_ in the form and in all its integrators.
   void SetTime(const real_t &t_);
   /// Set the time step @a dt_ in the form and in all its integrators.
   void SetTimeStep(const real_t &dt_);

   /// Set the time and the time step, see SetTime() and SetTimeStep().
   void SetTimeAndStep(const real_t &t_, const real_t &dt_)
   {
      SetTime(t_);
      SetTimeStep(dt_);
   }

   /// Set the initial state x0 from the true-dof vector @a x0_.
   virtual void SetInitialSolution(const Vector &x0_);

   /// Adds new Time dependent Domain Integrator.
   void AddTimeDepDomainIntegrator(TimeDepNonlinearFormIntegrator *nlfi)
   { tdnfi.Append(nlfi); tdnfi_marker.Append(NULL); }

   /// Adds new Time dependent Domain Integrator, restricted to specific attributes.
   void AddTimeDepDomainIntegrator(TimeDepNonlinearFormIntegrator *nlfi,
                                   Array<int> &elem_marker)
   { tdnfi.Append(nlfi); tdnfi_marker.Append(&elem_marker); }

   /// Access all Time dependent integrators added with AddTimeDepDomainIntegrator().
   Array<TimeDepNonlinearFormIntegrator*> *GetTDNFI() { return &tdnfi; }
   const Array<TimeDepNonlinearFormIntegrator*> *GetTDNFI() const { return &tdnfi; }

   /// Adds new Time dependent Boundary Integrator.
   void AddTimeDepBoundaryIntegrator(TimeDepNonlinearFormIntegrator *nlfi)
   { tbnfi.Append(nlfi); tbnfi_marker.Append(NULL); }

   /// Adds new Time dependent Boundary Integrator, restricted to specific attributes.
   void AddTimeDepBoundaryIntegrator(TimeDepNonlinearFormIntegrator *nlfi,
                                     Array<int> &elem_marker)
   { tbnfi.Append(nlfi); tbnfi_marker.Append(&elem_marker); }

   /// Access all integrators added with AddTimeDepBoundaryIntegrator().
   Array<TimeDepNonlinearFormIntegrator*> *GetTBNFI() { return &tbnfi; }
   const Array<TimeDepNonlinearFormIntegrator*> *GetTBNFI() const { return &tbnfi; }

   /// Adds new Time dependent Interior Face Integrator.
   void AddTimeDepInteriorFaceIntegrator(TimeDepNonlinearFormIntegrator *nlfi)
   { tfnfi.Append(nlfi); }

   /** @brief Access all interior face integrators added with
       AddTimeDepInteriorFaceIntegrator(). */
   const Array<TimeDepNonlinearFormIntegrator*>
   &GetTimeDepInteriorFaceIntegrators() const
   { return tfnfi; }

   /// Adds new Time dependent Boundary Face Integrator.
   void AddTimeDepBdrFaceIntegrator(TimeDepNonlinearFormIntegrator *nlfi)
   { tbfnfi.Append(nlfi); tbfnfi_marker.Append(NULL); }

   /** @brief Adds new Time dependent Boundary Face Integrator, restricted
       to specific boundary attributes. */
   void AddTimeDepBdrFaceIntegrator(TimeDepNonlinearFormIntegrator *nlfi,
                                    Array<int> &bdr_marker)
   { tbfnfi.Append(nlfi); tbfnfi_marker.Append(&bdr_marker); }

   /** @brief Access all boundary face integrators added with
       AddTimeDepBdrFaceIntegrator(). */
   const Array<TimeDepNonlinearFormIntegrator*> &GetTimeDepBdrFaceIntegrators()
   const { return tbfnfi; }

   /** @brief Evaluate the domain integrators that provide a libCEED path
       (TimeDepNonlinearFormIntegrator::GetCeedInfo()) with libCEED partial
       assembly (opt-in, off by default).

       Same as BlockTimeDepNonlinearForm::UseCeed() for a single field: the
       residual of these integrators is computed by libCEED, the other
       integrators keep their element loops, and GetGradient() returns a
       matrix-free operator (libCEED Jacobian actions plus the assembled
       gradients of the remaining integrators, with the prolongation and the
       essential dofs applied). Not combined with partial assembly through
       SetAssemblyLevel(). Interior face integrators are not supported in
       parallel in this mode. */
   void UseCeed(bool use = true);

   /// True if UseCeed() was called.
   bool UsesCeed() const { return use_ceed; }

   /** @brief The libCEED operator of domain integrator @a k (NULL if it is
       evaluated on the CPU). */
   ceed::TimeDepOperator *GetCeedOperator(int k) const
   { SetupCeed(); return CeedHandles(k) ? ceed_ops[k] : nullptr; }

   /** @brief Compute the energy corresponding to the rate @a dx, evaluated
       at the state x0 + dt*dx. */
   /** The rate @a dx must be a "GridFunction size" vector, i.e. its size must
       be fes->GetVSize(). */
   real_t GetGridFunctionEnergy(const Vector &dx) const;

   /** @brief Compute the energy corresponding to the true-dof rate @a dx,
       evaluated at the state x0 + dt*dx. */
   real_t GetEnergy(const Vector &dx) const override
   { return GetGridFunctionEnergy(Prolongate(dx)); }

   /// Evaluate the action of the TimeDepNonlinearForm.
   /** The input essential dofs in @a x will, generally, be non-zero. However,
       the output essential dofs in @a y will always be set to zero.

       Both the input and the output vectors, @a x and @a y, must be true-dof
       vectors, i.e. their size must be fes->GetTrueVSize(). */
   void Mult(const Vector &dx, Vector &y) const override;

   /** @brief Compute the gradient Operator of the TimeDepNonlinearForm with
       respect to the rate, at the true-dof rate @a dx. */
   /** The integrators are evaluated at the state x0 + dt*dx and the rate
       @a dx, as in Mult(). */
   Operator &GetGradient(const Vector &dx) const override
   { return GetGradient(dx, true); }

   /** @brief Compute the gradient Operator of the TimeDepNonlinearForm at the
       true-dof rate @a dx, with optional finalization and elimination. */
   /** @see GetGradient(const Vector &) */
   Operator &GetGradient(const Vector &dx, bool finalize) const override;

   /** @brief Compute the boundary reaction at the true-dof rate @a dx: the
       residual of Mult() with the essential boundary conditions released. */
   /** The result @a r is a true-dof vector of size Width(). After a
       converged solve it vanishes (up to the solver tolerance) at the free
       dofs, and at an essential dof A it is the consistent (variational)
       boundary flux tested with the basis function N_A, i.e.
       r_A ≈ ∫_Γ N_A flux, with the sign convention of the integrators.

       While the reaction is computed, the time-dependent integrators are
       evaluated only on the attributes whose marker entry is 1: an entry
       other than 0 and 1 (e.g. 2) keeps an integrator active in Mult() and
       GetGradient(), but excludes it from the reaction. This allows, e.g.,
       weakly imposed boundary conditions to be left out so that their
       boundary flux is recovered. Integrators without a marker are always
       evaluated.

       The essential dofs and markers are restored before returning. In
       parallel this is a collective call. */
   void GetBoundaryReaction(const Vector &dx, Vector &r);

   /** @brief Compute the nodal boundary flux at the true-dof rate @a dx on
       the boundary attributes marked in @a bdr_marker. */
   /** The flux at a true dof A on the marked boundary is r_A/m_A, where r is
       the boundary reaction, see GetBoundaryReaction(), and
       m_A = ∫_Γ N_A is the lumped boundary mass over the marked attributes,
       see LumpedBoundaryMass(). This is the consistent boundary flux with a
       lumped (nodal quadrature) boundary mass matrix. @a bdr_marker should
       normally mark the boundary where the solution is essential. The result
       @a flux is a true-dof vector of size Width() that is zero at the dofs
       not on the marked boundary. All dofs on the marked boundary must have
       a nonzero lumped mass; this holds for non-negative bases (low-order
       Lagrange, NURBS, Bernstein) but not, e.g., for the vertices of
       quadratic Lagrange triangles. */
   void GetBoundaryFlux(const Vector &dx, const Array<int> &bdr_marker,
                        Vector &flux);

   /** @brief Compute the integrated boundary reaction at the true-dof rate
       @a dx over each boundary attribute and vector component. */
   /** The entry flux(b, c) is the sum of the boundary reaction, see
       GetBoundaryReaction(), over the true dofs of vector component c on the
       boundary attribute b+1, whether these dofs are essential or not. A dof
       that lies on more than one boundary attribute (e.g. at a corner) is
       counted in the sum of each of them. The serial version sums the local
       true dofs; ParTimeDepNonlinearForm returns the global sums. */
   void ConservativeFlux(const Vector &dx, DenseMatrix &flux) override;

   /** @brief Destroy the TimeDepNonlinearForm including the owned
       TimeDepNonlinearFormIntegrator%s and gradient Operator. */
   virtual ~TimeDepNonlinearForm();
};


/** @brief Matrix-free gradient of a time-dependent (block) form whose domain
    integrators are evaluated with libCEED, see
    BlockTimeDepNonlinearForm::UseCeed().

    Acts on true-dof block vectors as y = P^T (sum_k J_k + A) P x0, with x0 =
    x with the essential entries set to zero, and y = x on the essential
    entries (as the assembled gradient with Matrix::DIAG_ONE elimination).
    J_k are the libCEED Jacobians, A the assembled gradient of the remaining
    integrators on L-vectors (optional), P the prolongations. */
class TimeDepCeedGradient : public Operator
{
   Array<int> toff, loff, ess;
   Array<const Operator *> P;
   Array<ceed::TimeDepOperator *> ops;
   const Operator *cpu;
   mutable Vector xt, xl, yl;
public:
   /** @param[in] toff  block offsets of the true-dof vectors
       @param[in] loff  block offsets of the L-vectors
       @param[in] P     prolongation of each block (NULL: identity)
       @param[in] ops   libCEED operators (not owned)
       @param[in] cpu   assembled gradient on L-vectors or NULL (not owned)
       @param[in] ess   essential true dofs of each block (block numbering) */
   TimeDepCeedGradient(const Array<int> &toff, const Array<int> &loff,
                       const Array<const Operator *> &P,
                       const Array<ceed::TimeDepOperator *> &ops,
                       const Operator *cpu,
                       const Array<const Array<int> *> &ess);
   void Mult(const Vector &x, Vector &y) const override;
};

/** @brief Block version of TimeDepNonlinearForm, defined on the Cartesian
    product of multiple FiniteElementSpace%s. */
class BlockTimeDepNonlinearForm : public BlockNonlinearForm
{

protected:

   /// Set of Time dependent Domain Integrators to be assembled (added).
   Array<BlockTimeDepNonlinearFormIntegrator*> tdnfi;
   Array<Array<int>*>                   tdnfi_marker;

   /// Set of Time dependent Boundary Integrators to be assembled (added).
   Array<BlockTimeDepNonlinearFormIntegrator*> tbnfi;
   Array<Array<int>*>                   tbnfi_marker;

   /// Set of Time dependent Interior Face Integrators to be assembled (added).
   Array<BlockTimeDepNonlinearFormIntegrator*> tfnfi;

   /// Set of Time dependent Boundary Face Integrators to be assembled (added).
   Array<BlockTimeDepNonlinearFormIntegrator*> tbfnfi;
   Array<Array<int>*>                   tbfnfi_marker;

   /// Specialized version of GetEnergy() for BlockVectors
   real_t GetEnergyBlocked(const BlockVector &bx, const BlockVector &bdx) const;

   /// Specialized version of Mult() for BlockVector%s
   /// Block L-Vector to Block L-Vector
   void MultBlocked(const BlockVector &bx,
                    const BlockVector &bdx,
                    BlockVector &by) const;

   /// Specialized version of GetGradient() for BlockVector
   void ComputeGradientBlocked(const BlockVector &bx,
                               const BlockVector &bdx,
                               bool finalize = true) const;

   /// Local (L-vector) rate, see Mult().
   mutable BlockVector dxs;

   /// Prolongated rate, kept separate from aux1, which holds the state.
   mutable BlockVector aux3;

   /// Prolongate the true-dof rate @a bdx into aux3, see Prolongate().
   const BlockVector &ProlongateRate(const BlockVector &bdx) const;

   /// Initial state (true-dof vector), see SetInitialSolution().
   Vector x0;
   /// Time step and time, see SetTimeAndStep().
   real_t dt = 0.0, t = 0.0;

   /// Current state x0 + dt*dx (true-dof vector).
   mutable Vector x;

   /// libCEED evaluation of the domain integrators, see UseCeed().
   bool use_ceed = false;
   /// One entry per domain integrator: its libCEED operator, or NULL.
   mutable Array<ceed::TimeDepOperator *> ceed_ops;
   mutable bool ceed_ready = false;
   /// Matrix-free gradient used with libCEED, see GetGradient().
   mutable Operator *ceed_grad = nullptr;
   mutable BlockOperator *ceed_cpu_grad = nullptr;

   /// Build the libCEED operators (once), see UseCeed().
   void SetupCeed() const;
   /// True if domain integrator @a k is evaluated with libCEED.
   bool CeedHandles(int k) const
   { return k < ceed_ops.Size() && ceed_ops[k] != nullptr; }
   /// True if any integrator is evaluated on the CPU (element loops).
   bool HasCpuIntegrators() const;
   /** Build the matrix-free gradient at the local state @a xs and rate
       @a dxs, with the prolongations @a prol (NULL entries: identity). */
   Operator &CeedGradient(const BlockVector &xs, const BlockVector &dxs,
                          const Array<const Operator *> &prol) const;

public:

   /// Construct an empty BlockTimeDepNonlinearForm, see SetSpaces().
   BlockTimeDepNonlinearForm()
      : BlockNonlinearForm()
   {}

   /// Construct a BlockTimeDepNonlinearForm on the given set of FiniteElementSpace%s.
   BlockTimeDepNonlinearForm(Array<FiniteElementSpace *> &f)
      : BlockNonlinearForm(f)
   {}

   /// Set the time @a t_ in the form and in all its integrators.
   void SetTime(const real_t &t_);
   /// Set the time step @a dt_ in the form and in all its integrators.
   void SetTimeStep(const real_t &dt_);

   /// Set the time and the time step, see SetTime() and SetTimeStep().
   void SetTimeAndStep(const real_t &t_, const real_t &dt_)
   {
      SetTime(t_);
      SetTimeStep(dt_);
   }

   /// Set the initial state x0 from the true-dof vector @a x0_.
   virtual void SetInitialSolution(const Vector &x0_);

   /// Adds new Time dependent Domain Integrator.
   void AddTimeDepDomainIntegrator(BlockTimeDepNonlinearFormIntegrator *nlfi)
   { tdnfi.Append(nlfi); tdnfi_marker.Append(NULL); }

   /// Adds new Time dependent Domain Integrator, restricted to specific attributes.
   void AddTimeDepDomainIntegrator(BlockTimeDepNonlinearFormIntegrator *nlfi,
                                   Array<int> &elem_marker)
   { tdnfi.Append(nlfi); tdnfi_marker.Append(&elem_marker); }

   /// Adds new Time dependent Boundary Integrator.
   void AddTimeDepBoundaryIntegrator(BlockTimeDepNonlinearFormIntegrator *nlfi)
   { tbnfi.Append(nlfi); tbnfi_marker.Append(NULL); }

   /// Adds new Time dependent Boundary Integrator, restricted to specific attributes.
   void AddTimeDepBoundaryIntegrator(BlockTimeDepNonlinearFormIntegrator *nlfi,
                                     Array<int> &elem_marker)
   { tbnfi.Append(nlfi); tbnfi_marker.Append(&elem_marker); }

   /// Adds new Time dependent Interior Face Integrator.
   void AddTimeDepInteriorFaceIntegrator(BlockTimeDepNonlinearFormIntegrator *nlfi)
   { tfnfi.Append(nlfi); }

   /// Adds new Time dependent Boundary Face Integrator.
   void AddTimeDepBdrFaceIntegrator(BlockTimeDepNonlinearFormIntegrator *nlfi)
   { tbfnfi.Append(nlfi); tbfnfi_marker.Append(NULL); }

   /** @brief Adds new Time dependent Boundary Face Integrator, restricted to
       specific boundary attributes. */
   void AddTimeDepBdrFaceIntegrator(BlockTimeDepNonlinearFormIntegrator *nlfi,
                                    Array<int> &bdr_marker)
   { tbfnfi.Append(nlfi); tbfnfi_marker.Append(&bdr_marker); }

   /** @brief Evaluate the domain integrators that provide a libCEED path
       (BlockTimeDepNonlinearFormIntegrator::GetCeedInfo()) with libCEED
       partial assembly (opt-in, off by default).

       The residual of these integrators is computed by libCEED, the other
       integrators keep their element loops. GetGradient() then returns a
       matrix-free operator: the libCEED Jacobian actions plus the assembled
       gradients of the remaining integrators, with the prolongations and the
       essential dofs (diagonal one) applied. The device must be configured
       for libCEED (e.g. "ceed-cpu" or "ceed-cuda"). Call after adding the
       integrators and before the first Mult(). Interior face integrators are
       not supported in parallel in this mode. */
   void UseCeed(bool use = true);

   /// True if UseCeed() was called.
   bool UsesCeed() const { return use_ceed; }

   /** @brief The libCEED operator of domain integrator @a k (NULL if it is
       evaluated on the CPU). Available after the first Mult(). */
   ceed::TimeDepOperator *GetCeedOperator(int k) const
   { SetupCeed(); return CeedHandles(k) ? ceed_ops[k] : nullptr; }

   /** @brief Compute the energy corresponding to the true-dof rate @a dx,
       evaluated at the state x0 + dt*dx. */
   real_t GetEnergy(const Vector &dx) const override;

   /// Method is only called in serial, the parallel version calls MultBlocked
   /// directly.
   void Mult(const Vector &dx, Vector &y) const override;

   /// Method is only called in serial, the parallel version calls
   /// GetGradientBlocked directly.
   Operator &GetGradient(const Vector &dx) const override;

   /** @brief Compute the boundary reaction at the true-dof rate @a dx: the
       residual of Mult() with the essential boundary conditions of all
       blocks released. */
   /** The result @a r is a block true-dof vector of size Width(). The
       integrator markers are treated as in
       TimeDepNonlinearForm::GetBoundaryReaction(): only the entries equal to
       1 are active while the reaction is computed. In parallel this is a
       collective call. */
   void GetBoundaryReaction(const Vector &dx, Vector &r);

   /** @brief Compute the nodal boundary flux at the true-dof rate @a dx,
       block by block, see TimeDepNonlinearForm::GetBoundaryFlux(). */
   /** The flux of block s is computed on the boundary attributes marked in
       @a bdr_marker[s]; if that pointer is NULL the flux of block s is zero.
       The result @a flux is a block true-dof vector of size Width(). */
   void GetBoundaryFlux(const Vector &dx,
                        const Array<Array<int> *> &bdr_marker,
                        Vector &flux);

   /** @brief Compute the integrated boundary reaction at the true-dof rate
       @a dx over each boundary attribute and vector component of all
       blocks. */
   /** The entry flux(b, c) is the sum of the boundary reaction, see
       GetBoundaryReaction(), over the true dofs on the boundary attribute
       b+1, where c counts the vector components of all blocks. A dof that
       lies on more than one boundary attribute is counted in the sum of each
       of them, see TimeDepNonlinearForm::ConservativeFlux(). The serial
       version sums the local true dofs; ParBlockTimeDepNonlinearForm returns
       the global sums. */
   void ConservativeFlux(const Vector &dx, DenseMatrix &flux) override;

   /// Destructor.
   virtual ~BlockTimeDepNonlinearForm();
};


/** @brief Implicit TimeDependentOperator that solves for the rate of a
    TimeDepNonlinearForm in ImplicitSolve(). */
/** The @a solver is typically a NewtonSolver: it is called with an empty
    (i.e. zero) right-hand side and a zero initial guess. */
class Evolution : public TimeDependentOperator
{
private:
   TimeDepNonlinearForm *form;
   IterativeSolver &solver;
   bool consistent_start = false;
   bool compute_flux = false;

public:

   /** @brief Boundary fluxes of the last time step, see
       TimeDepNonlinearForm::ConservativeFlux(). */
   /** Only computed if enabled with SetComputeBoundaryFlux(); empty
       otherwise. */
   mutable DenseMatrix bdr_flux;

   /** @brief Enable or disable the computation of #bdr_flux after each
       ImplicitSolve(). */
   /** The default is false. When enabled, every time step costs one more
       residual evaluation. */
   void SetComputeBoundaryFlux(bool flag) { compute_flux = flag; }

   /// Return true if #bdr_flux is computed after each ImplicitSolve().
   bool GetComputeBoundaryFlux() const { return compute_flux; }

   /// Construct the operator; sets @a form as the operator of @a solver.
   Evolution(TimeDepNonlinearForm &form,
             IterativeSolver &solver);

   /** @brief Solve for the rate @a k such that the form residual at the
       state @a x + @a dt*@a k vanishes. */
   void ImplicitSolve(const real_t dt,
                      const Vector &x,
                      Vector &k) override;

   /** @brief Compute the rate @a k at state @a x.

       By default (consistent start off) this returns k = 0. If consistent
       start is enabled, it solves R(x,k) = 0 for the rate k with the state x
       fixed (time step dt = 0). See SetConsistentStart(). */
   void Mult(const Vector &x, Vector &k) const override;

   /** @brief Enable or disable the consistent start (default: off).

       If true, Mult(x,k) solves R(x,k) = 0 for the rate k with x fixed
       (dt = 0). This is used e.g. by GeneralizedAlphaSolver to compute the
       initial rate. Requires: every unknown has a rate in R (dR/drate
       nonsingular), and dt enters the integrators only as Jacobian scaling.
       Not valid for DAEs (e.g. incompressible NS pressure). */
   void SetConsistentStart(bool cs = true) { consistent_start = cs; }

   /// Return true if the consistent start is enabled.
   bool GetConsistentStart() const { return consistent_start; }

   /// Destructor
   ~Evolution() {}
};


/// Block version of Evolution, for a BlockTimeDepNonlinearForm.
class BlockEvolution : public TimeDependentOperator
{
private:
   BlockTimeDepNonlinearForm *bform;
   IterativeSolver &solver;
   bool consistent_start = false;
   bool compute_flux = true;

public:

   /** @brief Boundary fluxes of the last time step, see
       BlockTimeDepNonlinearForm::ConservativeFlux(). */
   /** Only computed if enabled with SetComputeBoundaryFlux(); empty
       otherwise. */
   mutable DenseMatrix bdr_flux;

   /** @brief Enable or disable the computation of #bdr_flux after each
       ImplicitSolve(). */
   /** The default is true, for compatibility: BlockEvolution has always
       computed the fluxes. Each time step then costs one more residual
       evaluation (and, in parallel, a reduction). Note that the default of
       Evolution is false. */
   void SetComputeBoundaryFlux(bool flag) { compute_flux = flag; }

   /// Return true if #bdr_flux is computed after each ImplicitSolve().
   bool GetComputeBoundaryFlux() const { return compute_flux; }

   /// Construct the operator; sets @a form as the operator of @a solver.
   BlockEvolution(BlockTimeDepNonlinearForm &form,
                  IterativeSolver &solver);

   /** @brief Solve for the rate @a k such that the form residual at the
       state @a x + @a dt*@a k vanishes. */
   void ImplicitSolve(const real_t dt,
                      const Vector &x,
                      Vector &k) override;

   /** @brief Compute the rate @a k at state @a x.

       By default (consistent start off) this returns k = 0. If consistent
       start is enabled, it solves R(x,k) = 0 for the rate k with the state x
       fixed (time step dt = 0). See SetConsistentStart(). */
   void Mult(const Vector &x, Vector &k) const override;

   /** @brief Enable or disable the consistent start (default: off).

       If true, Mult(x,k) solves R(x,k) = 0 for the rate k with x fixed
       (dt = 0). This is used e.g. by GeneralizedAlphaSolver to compute the
       initial rate. Requires: every unknown has a rate in R (dR/drate
       nonsingular), and dt enters the integrators only as Jacobian scaling.
       Not valid for DAEs (e.g. incompressible NS pressure). */
   void SetConsistentStart(bool cs = true) { consistent_start = cs; }

   /// Return true if the consistent start is enabled.
   bool GetConsistentStart() const { return consistent_start; }

   /// Destructor
   ~BlockEvolution() {}
};

}

#endif
