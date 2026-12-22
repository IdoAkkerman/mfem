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

#include "fem.hpp"
#include "../general/forall.hpp"
#include "ceed/interface/timedep.hpp"
#include <vector>

namespace mfem
{

void NonlinearForm::SetAssemblyLevel(AssemblyLevel assembly_level)
{
   if (ext)
   {
      MFEM_ABORT("the assembly level has already been set!");
   }
   assembly = assembly_level;
   switch (assembly)
   {
      case AssemblyLevel::NONE:
         ext = new MFNonlinearFormExtension(this);
         break;
      case AssemblyLevel::PARTIAL:
         ext = new PANonlinearFormExtension(this);
         break;
      case AssemblyLevel::LEGACY:
         // This is the default
         break;
      default:
         mfem_error("Unknown assembly level for this form.");
   }
}

void NonlinearForm::SetEssentialBC(const Array<int> &bdr_attr_is_ess,
                                   Vector *rhs)
{
   // virtual call, works in parallel too
   fes->GetEssentialTrueDofs(bdr_attr_is_ess, ess_tdof_list);

   if (rhs)
   {
      for (int i = 0; i < ess_tdof_list.Size(); i++)
      {
         (*rhs)(ess_tdof_list[i]) = 0.0;
      }
   }
}

void NonlinearForm::SetEssentialVDofs(const Array<int> &ess_vdofs_list)
{
   if (!P)
   {
      ess_vdofs_list.Copy(ess_tdof_list); // ess_vdofs_list --> ess_tdof_list
   }
   else
   {
      Array<int> ess_vdof_marker, ess_tdof_marker;
      FiniteElementSpace::ListToMarker(ess_vdofs_list, fes->GetVSize(),
                                       ess_vdof_marker);
      if (Serial())
      {
         fes->ConvertToConformingVDofs(ess_vdof_marker, ess_tdof_marker);
      }
      else
      {
#ifdef MFEM_USE_MPI
         ParFiniteElementSpace *pf = dynamic_cast<ParFiniteElementSpace*>(fes);
         ess_tdof_marker.SetSize(pf->GetTrueVSize());
         pf->Dof_TrueDof_Matrix()->BooleanMultTranspose(1, ess_vdof_marker,
                                                        0, ess_tdof_marker);
#else
         MFEM_ABORT("internal MFEM error");
#endif
      }
      FiniteElementSpace::MarkerToList(ess_tdof_marker, ess_tdof_list);
   }
}

real_t NonlinearForm::GetGridFunctionEnergy(const Vector &x) const
{
   if (ext)
   {
      MFEM_VERIFY(!fnfi.Size(), "Interior faces terms not yet implemented!");
      MFEM_VERIFY(!bfnfi.Size(), "Boundary face terms not yet implemented!");
      return ext->GetGridFunctionEnergy(x);
   }

   Array<int> vdofs;
   Vector el_x;
   const FiniteElement *fe;
   ElementTransformation *T;
   Mesh *mesh = fes->GetMesh();
   real_t energy = 0.0;

   if (dnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < dnfi.Size(); k++)
      {
         if (dnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *dnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNE(); i++)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         fe = fes->GetFE(i);
         fes->GetElementVDofs(i, vdofs, doftrans);
         T = fes->GetElementTransformation(i);
         x.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         for (int k = 0; k < dnfi.Size(); k++)
         {
            if (dnfi_marker[k] &&
                (*dnfi_marker[k])[attr-1] == 0) { continue; }

            energy += dnfi[k]->GetElementEnergy(*fe, *T, el_x);
         }
      }
   }

   if (bnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bnfi.Size(); k++)
      {
         if (bnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         fe = fes->GetBE(i);
         fes->GetBdrElementVDofs(i, vdofs, doftrans);
         T = fes->GetBdrElementTransformation(i);
         x.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         for (int k = 0; k < bnfi.Size(); k++)
         {
            if (bnfi_marker[k] &&
                (*bnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            energy += bnfi[k]->GetElementEnergy(*fe, *T, el_x);
         }
      }

   }

   if (fnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from interior face terms");
   }

   if (bfnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from boundary face terms");
   }

   return energy;
}

const Vector &NonlinearForm::Prolongate(const Vector &x) const
{
   MFEM_VERIFY(x.Size() == Width(), "invalid input Vector size");
   if (P)
   {
      aux1.SetSize(P->Height());
      P->Mult(x, aux1);
      return aux1;
   }
   return x;
}

void NonlinearForm::Mult(const Vector &x, Vector &y) const
{
   const Vector &px = Prolongate(x);
   if (P) { aux2.SetSize(P->Height()); }

   // If we are in parallel, ParNonLinearForm::Mult uses the aux2 vector. In
   // serial, place the result directly in y (when there is no P).
   Vector &py = P ? aux2 : y;

   if (ext)
   {
      ext->Mult(px, py);
      if (Serial())
      {
         if (cP) { cP->MultTranspose(py, y); }
         const int N = ess_tdof_list.Size();
         const auto tdof = ess_tdof_list.Read();
         auto Y = y.ReadWrite();
         mfem::forall(N, [=] MFEM_HOST_DEVICE (int i) { Y[tdof[i]] = 0.0; });
      }
      // In parallel, the result is in 'py' which is an alias for 'aux2'.
      return;
   }

   Array<int> vdofs;
   Vector el_x, el_y;
   const FiniteElement *fe;
   ElementTransformation *T;
   Mesh *mesh = fes->GetMesh();

   py = 0.0;

   if (dnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < dnfi.Size(); k++)
      {
         if (dnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *dnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNE(); i++)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         fe = fes->GetFE(i);
         fes->GetElementVDofs(i, vdofs, doftrans);
         T = fes->GetElementTransformation(i);
         px.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         for (int k = 0; k < dnfi.Size(); k++)
         {
            if (dnfi_marker[k] &&
                (*dnfi_marker[k])[attr-1] == 0) { continue; }

            dnfi[k]->AssembleElementVector(*fe, *T, el_x, el_y);
            doftrans.TransformDual(el_y);
            py.AddElementVector(vdofs, el_y);
         }
      }
   }

   if (bnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bnfi.Size(); k++)
      {
         if (bnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         fe = fes->GetBE(i);

         fes->GetBdrElementVDofs(i, vdofs, doftrans);
         T = fes->GetBdrElementTransformation(i);
         px.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         for (int k = 0; k < bnfi.Size(); k++)
         {
            if (bnfi_marker[k] &&
                (*bnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            bnfi[k]->AssembleElementVector(*fe, *T, el_x, el_y);
            doftrans.TransformDual(el_y);
            py.AddElementVector(vdofs, el_y);
         }
      }
   }

   if (fnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;
      Array<int> vdofs2;

      for (int i = 0; i < mesh->GetNumFaces(); i++)
      {
         tr = mesh->GetInteriorFaceTransformations(i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            fes->GetElementVDofs(tr->Elem2No, vdofs2);
            vdofs.Append (vdofs2);

            px.GetSubVector(vdofs, el_x);

            fe1 = fes->GetFE(tr->Elem1No);
            fe2 = fes->GetFE(tr->Elem2No);

            for (int k = 0; k < fnfi.Size(); k++)
            {
               fnfi[k]->AssembleFaceVector(*fe1, *fe2, *tr, el_x, el_y);
               py.AddElementVector(vdofs, el_y);
            }
         }
      }
   }

   if (bfnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bfnfi.Size(); k++)
      {
         if (bfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < fes -> GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations (i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            px.GetSubVector(vdofs, el_x);

            fe1 = fes->GetFE(tr->Elem1No);
            // The fe2 object is really a dummy and not used on the boundaries,
            // but we can't dereference a NULL pointer, and we don't want to
            // actually make a fake element.
            fe2 = fe1;
            for (int k = 0; k < bfnfi.Size(); k++)
            {
               if (bfnfi_marker[k] &&
                   (*bfnfi_marker[k])[bdr_attr-1] == 0) { continue; }

               bfnfi[k]->AssembleFaceVector(*fe1, *fe2, *tr, el_x, el_y);
               py.AddElementVector(vdofs, el_y);
            }
         }
      }
   }

   if (Serial())
   {
      if (cP) { cP->MultTranspose(py, y); }

      y.HostReadWrite();
      ess_tdof_list.HostRead();
      for (int i = 0; i < ess_tdof_list.Size(); i++)
      {
         y(ess_tdof_list[i]) = 0.0;
      }
      // y(ess_tdof_list[i]) = x(ess_tdof_list[i]);
   }
   // In parallel, the result is in 'py' which is an alias for 'aux2'.
}

Operator &NonlinearForm::GetGradient(const Vector &x, bool finalize) const
{
   if (ext)
   {
      hGrad.Clear();
      Operator &grad = ext->GetGradient(Prolongate(x));
      Operator *Gop;
      grad.FormSystemOperator(ess_tdof_list, Gop);
      hGrad.Reset(Gop);
      // In both serial and parallel, when using extension, we return the final
      // global true-dof gradient with imposed b.c.
      return *hGrad;
   }

   const int skip_zeros = 0;
   Array<int> vdofs;
   Vector el_x;
   DenseMatrix elmat;
   const FiniteElement *fe;
   ElementTransformation *T;
   Mesh *mesh = fes->GetMesh();
   const Vector &px = Prolongate(x);

   if (Grad == NULL)
   {
      Grad = new SparseMatrix(fes->GetVSize());
   }
   else
   {
      *Grad = 0.0;
   }

   if (dnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < dnfi.Size(); k++)
      {
         if (dnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *dnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNE(); i++)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         fe = fes->GetFE(i);
         fes->GetElementVDofs(i, vdofs, doftrans);
         T = fes->GetElementTransformation(i);
         px.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         for (int k = 0; k < dnfi.Size(); k++)
         {
            if (dnfi_marker[k] &&
                (*dnfi_marker[k])[attr-1] == 0) { continue; }

            dnfi[k]->AssembleElementGrad(*fe, *T, el_x, elmat);
            doftrans.TransformDual(elmat);
            Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
            // Grad->AddSubMatrix(vdofs, vdofs, elmat, 1);
         }
      }
   }

   if (bnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bnfi.Size(); k++)
      {
         if (bnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         fe = fes->GetBE(i);
         fes->GetBdrElementVDofs(i, vdofs, doftrans);
         T = fes->GetBdrElementTransformation(i);
         px.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         for (int k = 0; k < bnfi.Size(); k++)
         {
            if (bnfi_marker[k] &&
                (*bnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            bnfi[k]->AssembleElementGrad(*fe, *T, el_x, elmat);
            doftrans.TransformDual(elmat);
            Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
         }
      }
   }

   if (fnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;
      Array<int> vdofs2;

      for (int i = 0; i < mesh->GetNumFaces(); i++)
      {
         tr = mesh->GetInteriorFaceTransformations(i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            fes->GetElementVDofs(tr->Elem2No, vdofs2);
            vdofs.Append (vdofs2);

            px.GetSubVector(vdofs, el_x);

            fe1 = fes->GetFE(tr->Elem1No);
            fe2 = fes->GetFE(tr->Elem2No);

            for (int k = 0; k < fnfi.Size(); k++)
            {
               fnfi[k]->AssembleFaceGrad(*fe1, *fe2, *tr, el_x, elmat);
               Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
            }
         }
      }
   }

   if (bfnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bfnfi.Size(); k++)
      {
         if (bfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < fes -> GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations (i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            px.GetSubVector(vdofs, el_x);

            fe1 = fes->GetFE(tr->Elem1No);
            // The fe2 object is really a dummy and not used on the boundaries,
            // but we can't dereference a NULL pointer, and we don't want to
            // actually make a fake element.
            fe2 = fe1;
            for (int k = 0; k < bfnfi.Size(); k++)
            {
               if (bfnfi_marker[k] &&
                   (*bfnfi_marker[k])[bdr_attr-1] == 0) { continue; }

               bfnfi[k]->AssembleFaceGrad(*fe1, *fe2, *tr, el_x, elmat);
               Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
            }
         }
      }
   }

   if (!finalize) { return *Grad; }

   if (!Grad->Finalized())
   {
      Grad->Finalize(skip_zeros);
   }

   SparseMatrix *mGrad = Grad;
   if (Serial())
   {
      if (cP)
      {
         delete cGrad;
         cGrad = RAP(*cP, *Grad, *cP);
         mGrad = cGrad;
      }
      for (int i = 0; i < ess_tdof_list.Size(); i++)
      {
         mGrad->EliminateRowCol(ess_tdof_list[i]);
      }
   }

   return *mGrad;
}

void NonlinearForm::Update()
{
   if (sequence == fes->GetSequence()) { return; }

   height = width = fes->GetTrueVSize();
   delete cGrad; cGrad = NULL;
   delete Grad; Grad = NULL;
   hGrad.Clear();
   ess_tdof_list.SetSize(0); // essential b.c. will need to be set again
   sequence = fes->GetSequence();
   // Do not modify aux1 and aux2, their size will be set before use.
   P = fes->GetProlongationMatrix();
   cP = dynamic_cast<const SparseMatrix*>(P);

   if (ext) { ext->Update(); }
}

void NonlinearForm::Setup()
{
   if (ext) { ext->Assemble(); }
}

NonlinearForm::~NonlinearForm()
{
   delete cGrad;
   delete Grad;
   if (!extern_bfs)
   {
      for (int i = 0; i <  dnfi.Size(); i++) { delete  dnfi[i]; }
      for (int i = 0; i <  bnfi.Size(); i++) { delete  bnfi[i]; }
      for (int i = 0; i <  fnfi.Size(); i++) { delete  fnfi[i]; }
      for (int i = 0; i < bfnfi.Size(); i++) { delete bfnfi[i]; }
   }
   delete ext;
}


BlockNonlinearForm::BlockNonlinearForm() :
   fes(0), BlockGrad(NULL)
{
   height = 0;
   width = 0;
}

void BlockNonlinearForm::SetSpaces(Array<FiniteElementSpace *> &f)
{
   delete BlockGrad;
   BlockGrad = NULL;
   for (int i=0; i<Grads.NumRows(); ++i)
   {
      for (int j=0; j<Grads.NumCols(); ++j)
      {
         delete Grads(i,j);
         delete cGrads(i,j);
      }
   }
   for (int i = 0; i < ess_tdofs.Size(); ++i)
   {
      delete ess_tdofs[i];
   }

   height = 0;
   width = 0;
   f.Copy(fes);
   block_offsets.SetSize(f.Size() + 1);
   block_trueOffsets.SetSize(f.Size() + 1);
   block_offsets[0] = 0;
   block_trueOffsets[0] = 0;

   for (int i=0; i<fes.Size(); ++i)
   {
      block_offsets[i+1] = fes[i]->GetVSize();
      block_trueOffsets[i+1] = fes[i]->GetTrueVSize();
   }

   block_offsets.PartialSum();
   block_trueOffsets.PartialSum();

   height = block_trueOffsets[fes.Size()];
   width = block_trueOffsets[fes.Size()];

   Grads.SetSize(fes.Size(), fes.Size());
   Grads = NULL;

   cGrads.SetSize(fes.Size(), fes.Size());
   cGrads = NULL;

   P.SetSize(fes.Size());
   cP.SetSize(fes.Size());
   ess_tdofs.SetSize(fes.Size());
   for (int s = 0; s < fes.Size(); ++s)
   {
      // Retrieve prolongation matrix for each FE space
      P[s] = fes[s]->GetProlongationMatrix();
      cP[s] = dynamic_cast<const SparseMatrix *>(P[s]);

      // If the P Operator exists and its type is not SparseMatrix, this
      // indicates the Operator is part of parallel run.
      if (P[s] && !cP[s])
      {
         is_serial = false;
      }

      // If the P Operator exists and its type is SparseMatrix, this indicates
      // the Operator is serial but needs prolongation on assembly.
      if (cP[s])
      {
         needs_prolongation = true;
      }

      ess_tdofs[s] = new Array<int>;
   }
}

BlockNonlinearForm::BlockNonlinearForm(Array<FiniteElementSpace *> &f) :
   fes(0), BlockGrad(NULL)
{
   SetSpaces(f);
}

void BlockNonlinearForm::SetEssentialBC(
   const Array<Array<int>*> &bdr_attr_is_ess, Array<Vector*> &rhs)
{
   for (int s = 0; s < fes.Size(); ++s)
   {
      fes[s]->GetEssentialTrueDofs(*bdr_attr_is_ess[s], *ess_tdofs[s]);

      if (rhs[s])
      {
         rhs[s]->SetSubVector(*ess_tdofs[s], 0.0);
      }
   }
}

void BlockNonlinearForm::SetEssentialTrueDofs(
   const Array<Array<int>*> &ess_tdof_list, Array<Vector*> &rhs)
{
   for (int s = 0; s < fes.Size(); ++s)
   {
      *ess_tdofs[s] = *ess_tdof_list[s];
      if (rhs[s])
      {
         rhs[s]->SetSubVector(*ess_tdofs[s], 0.0);
      }
   }
}

real_t BlockNonlinearForm::GetEnergyBlocked(const BlockVector &bx) const
{
   Array<Array<int> *> vdofs(fes.Size());
   Array<Vector *> el_x(fes.Size());
   Array<const Vector *> el_x_const(fes.Size());
   Array<const FiniteElement *> fe(fes.Size());
   ElementTransformation *T;
   Mesh *mesh = fes[0]->GetMesh();
   real_t energy = 0.0;

   for (int i=0; i<fes.Size(); ++i)
   {
      el_x_const[i] = el_x[i] = new Vector();
      vdofs[i] = new Array<int>;
   }

   if (dnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < dnfi.Size(); k++)
      {
         if (dnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *dnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes[0]->GetNE(); ++i)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         T = fes[0]->GetElementTransformation(i);
         for (int s=0; s<fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetFE(i);
            fes[s]->GetElementVDofs(i, *vdofs[s], doftrans);
            bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
            doftrans.InvTransformPrimal(*el_x[s]);
         }

         for (int k = 0; k < dnfi.Size(); ++k)
         {
            if (dnfi_marker[k] &&
                (*dnfi_marker[k])[attr-1] == 0) { continue; }

            energy += dnfi[k]->GetElementEnergy(fe, *T, el_x_const);
         }
      }
   }

   if (bnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bnfi.Size(); k++)
      {
         if (bnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < mesh->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         T = fes[0]->GetBdrElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetBE(i);
            fes[s]->GetBdrElementVDofs(i, *(vdofs[s]), doftrans);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans.InvTransformPrimal(*el_x[s]);
         }

         for (int k = 0; k < bnfi.Size(); k++)
         {
            if (bnfi_marker[k] &&
                (*bnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            energy += bnfi[k]->GetElementEnergy(fe, *T, el_x_const);
         }
      }
   }

   // free the allocated memory
   for (int i = 0; i < fes.Size(); ++i)
   {
      delete el_x[i];
      delete vdofs[i];
   }

   if (fnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from interior face terms");
   }

   if (bfnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from boundary face terms");
   }

   return energy;
}

real_t BlockNonlinearForm::GetEnergy(const Vector &x) const
{
   xs.Update(const_cast<Vector&>(x), block_offsets);
   return GetEnergyBlocked(xs);
}

void BlockNonlinearForm::MultBlocked(const BlockVector &bx,
                                     BlockVector &by) const
{
   Array<Array<int> *>vdofs(fes.Size());
   Array<Array<int> *>vdofs2(fes.Size());
   Array<Vector *> el_x(fes.Size());
   Array<const Vector *> el_x_const(fes.Size());
   Array<Vector *> el_y(fes.Size());
   Array<const FiniteElement *> fe(fes.Size());
   Array<const FiniteElement *> fe2(fes.Size());
   ElementTransformation *T;
   std::vector<DofTransformation> doftrans(fes.Size());
   Mesh *mesh = fes[0]->GetMesh();

   by.UseDevice(true);
   by = 0.0;
   by.SyncToBlocks();
   for (int s=0; s<fes.Size(); ++s)
   {
      el_x_const[s] = el_x[s] = new Vector();
      el_y[s] = new Vector();
      vdofs[s] = new Array<int>;
      vdofs2[s] = new Array<int>;
   }

   if (dnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < dnfi.Size(); k++)
      {
         if (dnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *dnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      for (int i = 0; i < fes[0]->GetNE(); ++i)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         T = fes[0]->GetElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fes[s]->GetElementVDofs(i, *(vdofs[s]), doftrans[s]);
            fe[s] = fes[s]->GetFE(i);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
         }

         for (int k = 0; k < dnfi.Size(); ++k)
         {
            if (dnfi_marker[k] &&
                (*dnfi_marker[k])[attr-1] == 0) { continue; }

            dnfi[k]->AssembleElementVector(fe, *T,
                                           el_x_const, el_y);

            for (int s=0; s<fes.Size(); ++s)
            {
               if (el_y[s]->Size() == 0) { continue; }
               doftrans[s].TransformDual(*el_y[s]);
               by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
            }
         }
      }
   }

   if (bnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bnfi.Size(); k++)
      {
         if (bnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         T = fes[0]->GetBdrElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fes[s]->GetBdrElementVDofs(i, *(vdofs[s]), doftrans[s]);
            fe[s] = fes[s]->GetBE(i);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
         }

         for (int k = 0; k < bnfi.Size(); k++)
         {
            if (bnfi_marker[k] &&
                (*bnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            bnfi[k]->AssembleElementVector(fe, *T, el_x_const, el_y);

            for (int s=0; s<fes.Size(); ++s)
            {
               if (el_y[s]->Size() == 0) { continue; }
               doftrans[s].TransformDual(*el_y[s]);
               by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
            }
         }
      }
   }


   if (fnfi.Size())
   {
      FaceElementTransformations *tr;

      for (int i = 0; i < mesh->GetNumFaces(); ++i)
      {
         tr = mesh->GetInteriorFaceTransformations(i);
         if (tr != NULL)
         {
            for (int s=0; s<fes.Size(); ++s)
            {
               fe[s] = fes[s]->GetFE(tr->Elem1No);
               fe2[s] = fes[s]->GetFE(tr->Elem2No);

               fes[s]->GetElementVDofs(tr->Elem1No, *(vdofs[s]));
               fes[s]->GetElementVDofs(tr->Elem2No, *(vdofs2[s]));

               vdofs[s]->Append(*(vdofs2[s]));

               bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            }

            for (int k = 0; k < fnfi.Size(); ++k)
            {

               fnfi[k]->AssembleFaceVector(fe, fe2, *tr, el_x_const, el_y);

               for (int s=0; s<fes.Size(); ++s)
               {
                  if (el_y[s]->Size() == 0) { continue; }
                  by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
               }
            }
         }
      }
   }

   if (bfnfi.Size())
   {
      FaceElementTransformations *tr;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bfnfi.Size(); ++k)
      {
         if (bfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); ++i)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); ++i)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations(i);
         if (tr != NULL)
         {
            for (int s=0; s<fes.Size(); ++s)
            {
               fe[s] = fes[s]->GetFE(tr->Elem1No);
               fe2[s] = fes[s]->GetFE(tr->Elem1No);

               fes[s]->GetElementVDofs(tr->Elem1No, *(vdofs[s]));
               bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            }

            for (int k = 0; k < bfnfi.Size(); ++k)
            {
               if (bfnfi_marker[k] &&
                   (*bfnfi_marker[k])[bdr_attr-1] == 0) { continue; }

               bfnfi[k]->AssembleFaceVector(fe, fe2, *tr, el_x_const, el_y);

               for (int s=0; s<fes.Size(); ++s)
               {
                  if (el_y[s]->Size() == 0) { continue; }
                  by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
               }
            }
         }
      }
   }

   for (int s=0; s<fes.Size(); ++s)
   {
      delete vdofs2[s];
      delete vdofs[s];
      delete el_y[s];
      delete el_x[s];
   }

   by.SyncFromBlocks();
}

const BlockVector &BlockNonlinearForm::Prolongate(const BlockVector &bx) const
{
   MFEM_VERIFY(bx.Size() == Width(), "invalid input BlockVector size");

   if (needs_prolongation)
   {
      aux1.Update(block_offsets);
      for (int s = 0; s < fes.Size(); s++)
      {
         if (P[s])
         {
            P[s]->Mult(bx.GetBlock(s), aux1.GetBlock(s));
         }
         else
         {
            aux1.GetBlock(s) = bx.GetBlock(s);
         }
      }
      return aux1;
   }
   return bx;
}

void BlockNonlinearForm::Mult(const Vector &x, Vector &y) const
{
   BlockVector bx(const_cast<Vector&>(x), block_trueOffsets);
   BlockVector by(y, block_trueOffsets);

   const BlockVector &pbx = Prolongate(bx);
   if (needs_prolongation)
   {
      aux2.Update(block_offsets);
   }
   BlockVector &pby = needs_prolongation ? aux2 : by;

   xs.Update(const_cast<BlockVector&>(pbx), block_offsets);
   ys.Update(pby, block_offsets);
   MultBlocked(xs, ys);

   for (int s = 0; s < fes.Size(); s++)
   {
      if (cP[s])
      {
         cP[s]->MultTranspose(pby.GetBlock(s), by.GetBlock(s));
      }
      else if (needs_prolongation)
      {
         by.GetBlock(s) = pby.GetBlock(s);
      }
      by.GetBlock(s).SetSubVector(*ess_tdofs[s], 0.0);
   }
}

void BlockNonlinearForm::ComputeGradientBlocked(const BlockVector &bx,
                                                bool finalize) const
{
   const int skip_zeros = 0;
   Array<Array<int> *> vdofs(fes.Size());
   Array<Array<int> *> vdofs2(fes.Size());
   Array<Vector *> el_x(fes.Size());
   Array<const Vector *> el_x_const(fes.Size());
   Array2D<DenseMatrix *> elmats(fes.Size(), fes.Size());
   Array<const FiniteElement *>fe(fes.Size());
   Array<const FiniteElement *>fe2(fes.Size());
   ElementTransformation * T;
   std::vector<DofTransformation> doftrans(fes.Size());
   Mesh *mesh = fes[0]->GetMesh();

   for (int i=0; i<fes.Size(); ++i)
   {
      el_x_const[i] = el_x[i] = new Vector();
      vdofs[i] = new Array<int>;
      vdofs2[i] = new Array<int>;
      for (int j=0; j<fes.Size(); ++j)
      {
         elmats(i,j) = new DenseMatrix();
      }
   }

   for (int i=0; i<fes.Size(); ++i)
   {
      for (int j=0; j<fes.Size(); ++j)
      {
         if (Grads(i,j) != NULL)
         {
            *Grads(i,j) = 0.0;
         }
         else
         {
            Grads(i,j) = new SparseMatrix(fes[i]->GetVSize(),
                                          fes[j]->GetVSize());
         }
      }
   }

   if (dnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < dnfi.Size(); k++)
      {
         if (dnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *dnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      for (int i = 0; i < fes[0]->GetNE(); ++i)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         T = fes[0]->GetElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetFE(i);
            fes[s]->GetElementVDofs(i, *vdofs[s], doftrans[s]);
            bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
         }

         for (int k = 0; k < dnfi.Size(); ++k)
         {
            if (dnfi_marker[k] &&
                (*dnfi_marker[k])[attr-1] == 0) { continue; }

            dnfi[k]->AssembleElementGrad(fe, *T, el_x_const, elmats);

            for (int j=0; j<fes.Size(); ++j)
            {
               for (int l=0; l<fes.Size(); ++l)
               {
                  if (elmats(j,l)->Height() == 0) { continue; }
                  TransformDual(doftrans[j], doftrans[l], *elmats(j,l));
                  Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                           *elmats(j,l), skip_zeros);
               }
            }
         }
      }
   }

   if (bnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bnfi.Size(); k++)
      {
         if (bnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         T = fes[0]->GetBdrElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetBE(i);
            fes[s]->GetBdrElementVDofs(i, *(vdofs[s]), doftrans[s]);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
         }

         for (int k = 0; k < bnfi.Size(); k++)
         {
            if (bnfi_marker[k] &&
                (*bnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            bnfi[k]->AssembleElementGrad(fe, *T, el_x_const, elmats);

            for (int j=0; j<fes.Size(); ++j)
            {
               for (int l=0; l<fes.Size(); ++l)
               {
                  if (elmats(j,l)->Height() == 0) { continue; }
                  TransformDual(doftrans[j], doftrans[l], *elmats(j,l));
                  Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                           *elmats(j,l), skip_zeros);
               }
            }
         }
      }
   }

   if (fnfi.Size())
   {
      FaceElementTransformations *tr;

      for (int i = 0; i < mesh->GetNumFaces(); ++i)
      {
         tr = mesh->GetInteriorFaceTransformations(i);

         for (int s=0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetFE(tr->Elem1No);
            fe2[s] = fes[s]->GetFE(tr->Elem2No);

            fes[s]->GetElementVDofs(tr->Elem1No, *vdofs[s]);
            fes[s]->GetElementVDofs(tr->Elem2No, *vdofs2[s]);
            vdofs[s]->Append(*(vdofs2[s]));

            bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
         }

         for (int k = 0; k < fnfi.Size(); ++k)
         {
            fnfi[k]->AssembleFaceGrad(fe, fe2, *tr, el_x_const, elmats);
            for (int j=0; j<fes.Size(); ++j)
            {
               for (int l=0; l<fes.Size(); ++l)
               {
                  if (elmats(j,l)->Height() == 0) { continue; }
                  Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                           *elmats(j,l), skip_zeros);
               }
            }
         }
      }
   }

   if (bfnfi.Size())
   {
      FaceElementTransformations *tr;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < bfnfi.Size(); ++k)
      {
         if (bfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *bfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); ++i)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); ++i)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations(i);
         if (tr != NULL)
         {
            for (int s = 0; s < fes.Size(); ++s)
            {
               fe[s] = fes[s]->GetFE(tr->Elem1No);
               fe2[s] = fe[s];

               fes[s]->GetElementVDofs(tr->Elem1No, *vdofs[s]);
               bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
            }

            for (int k = 0; k < bfnfi.Size(); ++k)
            {
               if (bfnfi_marker[k] &&
                   (*bfnfi_marker[k])[bdr_attr-1] == 0) { continue; }
               bfnfi[k]->AssembleFaceGrad(fe, fe2, *tr, el_x_const, elmats);
               for (int l=0; l<fes.Size(); ++l)
               {
                  for (int j=0; j<fes.Size(); ++j)
                  {
                     if (elmats(j,l)->Height() == 0) { continue; }
                     Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                              *elmats(j,l), skip_zeros);
                  }
               }
            }
         }
      }
   }

   if (finalize && !Grads(0,0)->Finalized())
   {
      for (int i=0; i<fes.Size(); ++i)
      {
         for (int j=0; j<fes.Size(); ++j)
         {
            Grads(i,j)->Finalize(skip_zeros);
         }
      }
   }

   for (int i=0; i<fes.Size(); ++i)
   {
      for (int j=0; j<fes.Size(); ++j)
      {
         delete elmats(i,j);
      }
      delete vdofs2[i];
      delete vdofs[i];
      delete el_x[i];
   }
}

Operator &BlockNonlinearForm::GetGradient(const Vector &x) const
{
   BlockVector bx(const_cast<Vector&>(x), block_trueOffsets);
   const BlockVector &pbx = Prolongate(bx);

   ComputeGradientBlocked(pbx);

   Array2D<SparseMatrix *> mGrads(fes.Size(), fes.Size());
   mGrads = Grads;
   if (needs_prolongation)
   {
      for (int s1 = 0; s1 < fes.Size(); ++s1)
      {
         for (int s2 = 0; s2 < fes.Size(); ++s2)
         {
            delete cGrads(s1, s2);
            if (cP[s1] && cP[s2])
            {
               cGrads(s1, s2) = RAP(*cP[s1], *Grads(s1, s2), *cP[s2]);
            }
            else if (cP[s1])
            {
               cGrads(s1, s2) = TransposeMult(*cP[s1], *Grads(s1, s2));
            }
            else if (cP[s2])
            {
               cGrads(s1, s2) = mfem::Mult(*Grads(s1, s2), *cP[s2]);
            }
            else
            {
               cGrads(s1, s2) = NULL;
               continue;
            }
            mGrads(s1, s2) = cGrads(s1, s2);
         }
      }
   }

   for (int s = 0; s < fes.Size(); ++s)
   {
      for (int i = 0; i < ess_tdofs[s]->Size(); ++i)
      {
         for (int j = 0; j < fes.Size(); ++j)
         {
            if (s == j)
            {
               mGrads(s, s)->EliminateRowCol((*ess_tdofs[s])[i],
                                             Matrix::DIAG_ONE);
            }
            else
            {
               mGrads(s, j)->EliminateRow((*ess_tdofs[s])[i]);
               mGrads(j, s)->EliminateCol((*ess_tdofs[s])[i]);
            }
         }
      }
   }

   delete BlockGrad;
   BlockGrad = new BlockOperator(block_trueOffsets);
   for (int i = 0; i < fes.Size(); ++i)
   {
      for (int j = 0; j < fes.Size(); ++j)
      {
         BlockGrad->SetBlock(i, j, mGrads(i, j));
      }
   }
   return *BlockGrad;
}

BlockNonlinearForm::~BlockNonlinearForm()
{
   delete BlockGrad;
   for (int i=0; i<fes.Size(); ++i)
   {
      for (int j=0; j<fes.Size(); ++j)
      {
         delete Grads(i,j);
         delete cGrads(i,j);
      }
      delete ess_tdofs[i];
   }

   for (int i = 0; i < dnfi.Size(); ++i)
   {
      delete dnfi[i];
   }

   for (int i = 0; i < bnfi.Size(); ++i)
   {
      delete bnfi[i];
   }

   for (int i = 0; i < fnfi.Size(); ++i)
   {
      delete fnfi[i];
   }

   for (int i = 0; i < bfnfi.Size(); ++i)
   {
      delete bfnfi[i];
   }

}

void TimeDepNonlinearForm::SetTime(const real_t &t_)
{
   t = t_;
   for (int i = 0; i <  tdnfi.Size(); i++)
   {
      tdnfi[i]->SetTime(t);
   }
   for (int i = 0; i <  tbnfi.Size(); i++)
   {
      tbnfi[i]->SetTime(t);
   }
   for (int i = 0; i <  tfnfi.Size(); i++)
   {
      tfnfi[i]->SetTime(t);
   }
   for (int i = 0; i < tbfnfi.Size(); i++)
   {
      tbfnfi[i]->SetTime(t);
   }
}

void TimeDepNonlinearForm::SetTimeStep(const real_t &dt_)
{
   dt = dt_;
   for (int i = 0; i <  tdnfi.Size(); i++)
   {
      tdnfi[i]->SetTimeStep(dt);
   }
   for (int i = 0; i <  tbnfi.Size(); i++)
   {
      tbnfi[i]->SetTimeStep(dt);
   }
   for (int i = 0; i <  tfnfi.Size(); i++)
   {
      tfnfi[i]->SetTimeStep(dt);
   }
   for (int i = 0; i < tbfnfi.Size(); i++)
   {
      tbfnfi[i]->SetTimeStep(dt);
   }
}

void TimeDepNonlinearForm::SetInitialSolution(const Vector &x0_)
{
   // The state x = x0 + dt*P*dx lives on the local dofs.
   x0 = Prolongate(x0_);
   x.SetSize(x0.Size());
}

real_t TimeDepNonlinearForm::GetGridFunctionEnergy(const Vector &dx) const
{
   add(x0,dt,dx,x);   // x = x0 + dt*dx

   if (ext)
   {
      MFEM_VERIFY(!fnfi.Size(), "Interior faces terms not yet implemented!");
      MFEM_VERIFY(!bfnfi.Size(), "Boundary face terms not yet implemented!");
      return ext->GetGridFunctionEnergy(x);
   }

   Array<int> vdofs;
   Vector el_x, el_dx;
   const FiniteElement *fe;
   ElementTransformation *T;
   Mesh *mesh = fes->GetMesh();
   real_t energy = 0.0;

   if (tdnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < tdnfi.Size(); k++)
      {
         if (tdnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *tdnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNE(); i++)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         fe = fes->GetFE(i);
         fes->GetElementVDofs(i, vdofs, doftrans);
         T = fes->GetElementTransformation(i);
         x.GetSubVector(vdofs, el_x);
         dx.GetSubVector(vdofs, el_dx);
         doftrans.InvTransformPrimal(el_x);
         doftrans.InvTransformPrimal(el_dx);
         for (int k = 0; k < tdnfi.Size(); k++)
         {
            if (tdnfi_marker[k] &&
                (*tdnfi_marker[k])[attr-1] == 0) { continue; }

            energy += tdnfi[k]->GetElementEnergy(*fe, *T, el_x, el_dx);
         }
      }
   }

   if (tbnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbnfi.Size(); k++)
      {
         if (tbnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         fe = fes->GetBE(i);
         fes->GetBdrElementVDofs(i, vdofs, doftrans);
         T = fes->GetBdrElementTransformation(i);
         x.GetSubVector(vdofs, el_x);
         dx.GetSubVector(vdofs, el_dx);
         doftrans.InvTransformPrimal(el_x);
         doftrans.InvTransformPrimal(el_dx);
         for (int k = 0; k < tbnfi.Size(); k++)
         {
            if (tbnfi_marker[k] &&
                (*tbnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            energy += tbnfi[k]->GetElementEnergy(*fe, *T, el_x, el_dx);
         }
      }
   }

   if (tfnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from interior face terms");
   }

   if (tbfnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from boundary face terms");
   }

   return energy;
}

void TimeDepNonlinearForm::Mult(const Vector &dx, Vector &y) const
{
   const Vector &pdx = Prolongate(dx);

   add(x0,dt,pdx,x);   // x = x0 + dt*dx

   const Vector &px = x;

   if (P) { aux2.SetSize(P->Height()); }

   // If we are in parallel, ParTimeDepNonlinearForm::Mult uses the aux2 vector. In
   // serial, place the result directly in y (when there is no P).
   Vector &py = P ? aux2 : y;
   MFEM_VERIFY(!(ext && use_ceed), "UseCeed() is not combined with an "
               "assembly level");
   SetupCeed();
   if (ext)
   {
      ext->Mult(px, py);
      if (Serial())
      {
         if (cP) { cP->MultTranspose(py, y); }
         const int N = ess_tdof_list.Size();
         const auto tdof = ess_tdof_list.Read();
         auto Y = y.ReadWrite();
         mfem::forall(N, [=] MFEM_HOST_DEVICE (int i) { Y[tdof[i]] = 0.0; });
      }
      // In parallel, the result is in 'py' which is an alias for 'aux2'.
      return;
   }
   Array<int> vdofs;
   Vector el_x, el_dx, el_y;
   const FiniteElement *fe;
   ElementTransformation *T;
   Mesh *mesh = fes->GetMesh();

   py = 0.0;

   if (tdnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < tdnfi.Size(); k++)
      {
         if (CeedHandles(k)) { continue; }
         if (tdnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *tdnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNE(); i++)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         fe = fes->GetFE(i);
         fes->GetElementVDofs(i, vdofs, doftrans);
         T = fes->GetElementTransformation(i);
         px.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);

         pdx.GetSubVector(vdofs, el_dx);
         doftrans.InvTransformPrimal(el_dx);

         for (int k = 0; k < tdnfi.Size(); k++)
         {
            if (CeedHandles(k)) { continue; }
            if (tdnfi_marker[k] &&
                (*tdnfi_marker[k])[attr-1] == 0) { continue; }
            tdnfi[k]->AssembleElementVector(*fe, *T, el_x, el_dx, el_y);
            doftrans.TransformDual(el_y);
            py.AddElementVector(vdofs, el_y);
         }
      }
   }

   if (tbnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbnfi.Size(); k++)
      {
         if (tbnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         fe = fes->GetBE(i);

         fes->GetBdrElementVDofs(i, vdofs, doftrans);
         T = fes->GetBdrElementTransformation(i);
         px.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         pdx.GetSubVector(vdofs, el_dx);
         doftrans.InvTransformPrimal(el_dx);
         for (int k = 0; k < tbnfi.Size(); k++)
         {
            if (tbnfi_marker[k] &&
                (*tbnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            tbnfi[k]->AssembleElementVector(*fe, *T, el_x, el_dx, el_y);
            doftrans.TransformDual(el_y);
            py.AddElementVector(vdofs, el_y);
         }
      }
   }

   if (tfnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;
      Array<int> vdofs2;

      for (int i = 0; i < mesh->GetNumFaces(); i++)
      {
         tr = mesh->GetInteriorFaceTransformations(i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            fes->GetElementVDofs(tr->Elem2No, vdofs2);
            vdofs.Append (vdofs2);

            px.GetSubVector(vdofs, el_x);
            pdx.GetSubVector(vdofs, el_dx);

            fe1 = fes->GetFE(tr->Elem1No);
            fe2 = fes->GetFE(tr->Elem2No);

            for (int k = 0; k < tfnfi.Size(); k++)
            {
               tfnfi[k]->AssembleFaceVector(*fe1, *fe2, *tr,
                                            el_x, el_dx, el_y);
               py.AddElementVector(vdofs, el_y);
            }
         }
      }
   }

   if (tbfnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbfnfi.Size(); k++)
      {
         if (tbfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < fes -> GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations (i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            px.GetSubVector(vdofs, el_x);
            pdx.GetSubVector(vdofs, el_dx);
            fe1 = fes->GetFE(tr->Elem1No);
            // The fe2 object is really a dummy and not used on the boundaries,
            // but we can't dereference a NULL pointer, and we don't want to
            // actually make a fake element.
            fe2 = fe1;
            for (int k = 0; k < tbfnfi.Size(); k++)
            {
               if (tbfnfi_marker[k] &&
                   (*tbfnfi_marker[k])[bdr_attr-1] == 0) { continue; }

               tbfnfi[k]->AssembleFaceVector(*fe1, *fe2, *tr, el_x, el_dx, el_y);
               py.AddElementVector(vdofs, el_y);
            }
         }
      }
   }

   for (int k = 0; k < ceed_ops.Size(); k++)
   {
      if (ceed_ops[k]) { ceed_ops[k]->AddMult(t, dt, px, pdx, py); }
   }

   if (Serial())
   {
      if (cP) { cP->MultTranspose(py, y); }

      y.HostReadWrite();
      ess_tdof_list.HostRead();
      for (int i = 0; i < ess_tdof_list.Size(); i++)
      {
         y(ess_tdof_list[i]) = 0.0;
      }
   }
   // In parallel, the result is in 'py' which is an alias for 'aux2'.
}

Operator &TimeDepNonlinearForm::GetGradient(const Vector &tdx,
                                            bool finalize) const
{
   if (use_ceed && finalize && Serial()) { return CeedGradient(tdx, cP); }

   const Vector &dx = Prolongate(tdx);

   add(x0,dt,dx,x);   // x = x0 + dt*dx
   SetupCeed();
   if (ext)
   {
      hGrad.Clear();
      Operator &grad = ext->GetGradient(x);
      Operator *Gop;
      grad.FormSystemOperator(ess_tdof_list, Gop);
      hGrad.Reset(Gop);
      // In both serial and parallel, when using extension, we return the final
      // global true-dof gradient with imposed b.c.
      return *hGrad;
   }

   const int skip_zeros = 0;
   Array<int> vdofs;
   Vector el_x, el_dx;
   DenseMatrix elmat;
   const FiniteElement *fe;
   ElementTransformation *T;
   Mesh *mesh = fes->GetMesh();

   if (Grad == NULL)
   {
      Grad = new SparseMatrix(fes->GetVSize());
   }
   else
   {
      *Grad = 0.0;
   }

   if (tdnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < tdnfi.Size(); k++)
      {
         if (CeedHandles(k)) { continue; }
         if (tdnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *tdnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNE(); i++)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         fe = fes->GetFE(i);
         fes->GetElementVDofs(i, vdofs, doftrans);
         T = fes->GetElementTransformation(i);
         x.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         dx.GetSubVector(vdofs, el_dx);
         doftrans.InvTransformPrimal(el_dx);
         for (int k = 0; k < tdnfi.Size(); k++)
         {
            if (CeedHandles(k)) { continue; }
            if (tdnfi_marker[k] &&
                (*tdnfi_marker[k])[attr-1] == 0) { continue; }

            tdnfi[k]->AssembleElementGrad(*fe, *T, el_x, el_dx, elmat);
            doftrans.TransformDual(elmat);
            Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
         }
      }
   }

   if (tbnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbnfi.Size(); k++)
      {
         if (tbnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         fe = fes->GetBE(i);
         fes->GetBdrElementVDofs(i, vdofs, doftrans);
         T = fes->GetBdrElementTransformation(i);
         x.GetSubVector(vdofs, el_x);
         doftrans.InvTransformPrimal(el_x);
         dx.GetSubVector(vdofs, el_dx);
         doftrans.InvTransformPrimal(el_dx);
         for (int k = 0; k < tbnfi.Size(); k++)
         {
            if (tbnfi_marker[k] &&
                (*tbnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            tbnfi[k]->AssembleElementGrad(*fe, *T, el_x, el_dx, elmat);
            doftrans.TransformDual(elmat);
            Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
         }
      }
   }

   if (tfnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;
      Array<int> vdofs2;

      for (int i = 0; i < mesh->GetNumFaces(); i++)
      {
         tr = mesh->GetInteriorFaceTransformations(i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            fes->GetElementVDofs(tr->Elem2No, vdofs2);
            vdofs.Append (vdofs2);

            x.GetSubVector(vdofs, el_x);
            dx.GetSubVector(vdofs, el_dx);

            fe1 = fes->GetFE(tr->Elem1No);
            fe2 = fes->GetFE(tr->Elem2No);

            for (int k = 0; k < tfnfi.Size(); k++)
            {
               tfnfi[k]->AssembleFaceGrad(*fe1, *fe2, *tr, el_x, el_dx, elmat);
               Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
            }
         }
      }
   }

   if (tbfnfi.Size())
   {
      FaceElementTransformations *tr;
      const FiniteElement *fe1, *fe2;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbfnfi.Size(); k++)
      {
         if (tbfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < fes -> GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations (i);
         if (tr != NULL)
         {
            fes->GetElementVDofs(tr->Elem1No, vdofs);
            x.GetSubVector(vdofs, el_x);
            dx.GetSubVector(vdofs, el_dx);
            fe1 = fes->GetFE(tr->Elem1No);
            // The fe2 object is really a dummy and not used on the boundaries,
            // but we can't dereference a NULL pointer, and we don't want to
            // actually make a fake element.
            fe2 = fe1;
            for (int k = 0; k < tbfnfi.Size(); k++)
            {
               if (tbfnfi_marker[k] &&
                   (*tbfnfi_marker[k])[bdr_attr-1] == 0) { continue; }

               tbfnfi[k]->AssembleFaceGrad(*fe1, *fe2, *tr, el_x, el_dx, elmat);
               Grad->AddSubMatrix(vdofs, vdofs, elmat, skip_zeros);
            }
         }
      }
   }

   if (!finalize) { return *Grad; }

   if (!Grad->Finalized())
   {
      Grad->Finalize(skip_zeros);
   }

   SparseMatrix *mGrad = Grad;
   if (Serial())
   {
      if (cP)
      {
         delete cGrad;
         cGrad = RAP(*cP, *Grad, *cP);
         mGrad = cGrad;
      }
      for (int i = 0; i < ess_tdof_list.Size(); i++)
      {
         mGrad->EliminateRowCol(ess_tdof_list[i]);
      }
   }

   return *mGrad;
}

void TimeDepNonlinearForm::UseCeed(bool use)
{
   use_ceed = use;
   for (int k = 0; k < ceed_ops.Size(); k++) { delete ceed_ops[k]; }
   ceed_ops.SetSize(0);
   ceed_ready = false;
}

void TimeDepNonlinearForm::SetupCeed() const
{
   if (!use_ceed || ceed_ready) { return; }
   Array<FiniteElementSpace *> fs(1);
   fs[0] = fes;
   Array<int> offsets({0, fes->GetVSize()});
   ceed_ops.SetSize(tdnfi.Size());
   ceed_ops = nullptr;
   for (int k = 0; k < tdnfi.Size(); k++)
   {
      ceed::TimeDepIntegratorInfo info;
      if (!tdnfi[k]->GetCeedInfo(*fes, info)) { continue; }
      ceed_ops[k] = new ceed::TimeDepOperator(fs, offsets, info,
                                              tdnfi_marker[k]);
   }
   ceed_ready = true;
}

bool TimeDepNonlinearForm::HasCpuIntegrators() const
{
   for (int k = 0; k < tdnfi.Size(); k++)
   {
      if (!CeedHandles(k)) { return true; }
   }
   return tbnfi.Size() + tfnfi.Size() + tbfnfi.Size() > 0;
}

Operator &TimeDepNonlinearForm::CeedGradient(const Vector &tdx,
                                             const Operator *prol) const
{
   SetupCeed();
   const Operator *cpu = nullptr;
   if (HasCpuIntegrators())
   {
      // (Re)assemble the local gradient of the remaining integrators
      GetGradient(tdx, false);
      if (!Grad->Finalized()) { Grad->Finalize(0); }
      cpu = Grad;
   }
   const Vector &dx = Prolongate(tdx);
   add(x0, dt, dx, x);   // x = x0 + dt*dx
   for (int k = 0; k < ceed_ops.Size(); k++)
   {
      if (ceed_ops[k]) { ceed_ops[k]->SetLinearizationPoint(t, dt, x, dx); }
   }
   Array<int> toff({0, Width()}), loff({0, fes->GetVSize()});
   Array<const Operator *> P({prol});
   Array<const Array<int> *> ess({&ess_tdof_list});
   delete ceed_grad;
   ceed_grad = new TimeDepCeedGradient(toff, loff, P, ceed_ops, cpu, ess);
   return *ceed_grad;
}

namespace
{

/* While alive, replace each non-NULL integrator marker in @a markers by a copy
   in which only the entries equal to 1 are active, see
   TimeDepNonlinearForm::GetBoundaryReaction(). The destructor restores the
   original markers. */
class ReactionMarkers
{
   Array<Array<int> *> &markers;
   Array<Array<int> *> saved;

public:
   explicit ReactionMarkers(Array<Array<int> *> &markers_)
      : markers(markers_), saved(markers_)
   {
      for (int i = 0; i < markers.Size(); i++)
      {
         if (!saved[i]) { continue; }
         Array<int> *m = new Array<int>(*saved[i]);
         for (int b = 0; b < m->Size(); b++)
         {
            (*m)[b] = ((*m)[b] == 1) ? 1 : 0;
         }
         markers[i] = m;
      }
   }

   ~ReactionMarkers()
   {
      for (int i = 0; i < markers.Size(); i++)
      {
         if (markers[i] != saved[i]) { delete markers[i]; }
         markers[i] = saved[i];
      }
   }
};

/* Divide the boundary reaction @a r (true dofs of @a fes) by the lumped
   boundary mass on the attributes in @a bdr_marker. The result @a flux must
   have the size of @a r; it is zero away from the marked boundary. */
void NodalBoundaryFlux(FiniteElementSpace &fes, const Array<int> &bdr_marker,
                       const Vector &r, Vector &flux)
{
   Vector mass;
   LumpedBoundaryMass(fes, bdr_marker, mass);
   Array<int> dofs;
   fes.GetEssentialTrueDofs(bdr_marker, dofs);

   MFEM_VERIFY(flux.Size() == r.Size(), "invalid flux size");
   flux = 0.0;
   r.HostRead();
   mass.HostRead();
   flux.HostReadWrite();
   for (int i = 0; i < dofs.Size(); i++)
   {
      const int d = dofs[i];
      MFEM_VERIFY(mass(d) != 0.0, "zero lumped boundary mass at true dof "
                  << d << ", see TimeDepNonlinearForm::GetBoundaryFlux()");
      flux(d) = r(d)/mass(d);
   }
}

/* Set the columns col, ..., col + vdim - 1 of @a flux to the sums of the
   reaction @a r (true dofs of @a fes) over the dofs of each boundary attribute
   and vector component. */
void BoundaryAttributeSums(const FiniteElementSpace &fes, const Vector &r,
                           DenseMatrix &flux, int col)
{
   const int nbdr = flux.Height();
   Array<int> bdr(nbdr), dofs;
   r.HostRead();
   for (int b = 0; b < nbdr; b++)
   {
      bdr = 0;
      bdr[b] = 1;
      for (int v = 0; v < fes.GetVDim(); v++)
      {
         fes.GetEssentialTrueDofs(bdr, dofs, v);
         real_t sum = 0.0;
         for (int i = 0; i < dofs.Size(); i++) { sum += r(dofs[i]); }
         flux(b, col + v) = sum;
      }
   }
}

/// Number of boundary attributes (the largest one) of @a mesh, 0 if none.
int NumBdrAttributes(const Mesh &mesh)
{
   return mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
}

} // anonymous namespace

void LumpedBoundaryMass(FiniteElementSpace &fes, const Array<int> &bdr_marker,
                        Vector &mass)
{
   Array<int> marker(bdr_marker);
   LinearForm lf(&fes);
   ConstantCoefficient one(1.0);
   Vector ones(fes.GetVDim());
   ones = 1.0;
   VectorConstantCoefficient vone(ones);
   if (fes.GetVDim() == 1)
   {
      lf.AddBoundaryIntegrator(new BoundaryLFIntegrator(one), marker);
   }
   else
   {
      lf.AddBoundaryIntegrator(new VectorBoundaryLFIntegrator(vone), marker);
   }
   lf.Assemble();

   mass.SetSize(fes.GetTrueVSize());
   const Operator *P = fes.GetProlongationMatrix();
   if (P) { P->MultTranspose(lf, mass); }
   else { mass = lf; }
}

void TimeDepNonlinearForm::GetBoundaryReaction(const Vector &dx, Vector &r)
{
   // Release the essential dofs and restrict the integrators to the marker
   // entries equal to 1, then restore both.
   Array<int> ess_saved;
   ess_saved.Swap(ess_tdof_list);
   {
      ReactionMarkers dm(tdnfi_marker), bm(tbnfi_marker), bfm(tbfnfi_marker);
      r.SetSize(Width());
      Mult(dx, r);
   }
   ess_saved.Swap(ess_tdof_list);
}

void TimeDepNonlinearForm::GetBoundaryFlux(const Vector &dx,
                                           const Array<int> &bdr_marker,
                                           Vector &flux)
{
   Vector r;
   GetBoundaryReaction(dx, r);
   flux.SetSize(r.Size());
   NodalBoundaryFlux(*fes, bdr_marker, r, flux);
}

void TimeDepNonlinearForm::ConservativeFlux(const Vector &dx,
                                            DenseMatrix &flux)
{
   Vector r;
   GetBoundaryReaction(dx, r);
   flux.SetSize(NumBdrAttributes(*fes->GetMesh()), fes->GetVDim());
   BoundaryAttributeSums(*fes, r, flux, 0);
}


TimeDepNonlinearForm::~TimeDepNonlinearForm()
{
   for (int k = 0; k < ceed_ops.Size(); k++) { delete ceed_ops[k]; }
   delete ceed_grad;
   if (!extern_bfs)
   {
      for (int i = 0; i <  tdnfi.Size(); i++) { delete  tdnfi[i]; }
      for (int i = 0; i <  tbnfi.Size(); i++) { delete  tbnfi[i]; }
      for (int i = 0; i <  tfnfi.Size(); i++) { delete  tfnfi[i]; }
      for (int i = 0; i < tbfnfi.Size(); i++) { delete tbfnfi[i]; }
   }
}

void BlockTimeDepNonlinearForm::SetTime(const real_t &t_)
{
   t = t_;
   for (int i = 0; i <  tdnfi.Size(); i++)
   {
      tdnfi[i]->SetTime(t);
   }
   for (int i = 0; i <  tbnfi.Size(); i++)
   {
      tbnfi[i]->SetTime(t);
   }
   for (int i = 0; i <  tfnfi.Size(); i++)
   {
      tfnfi[i]->SetTime(t);
   }
   for (int i = 0; i < tbfnfi.Size(); i++)
   {
      tbfnfi[i]->SetTime(t);
   }
}

void BlockTimeDepNonlinearForm::SetTimeStep(const real_t &dt_)
{
   dt = dt_;
   for (int i = 0; i <  tdnfi.Size(); i++)
   {
      tdnfi[i]->SetTimeStep(dt);
   }
   for (int i = 0; i <  tbnfi.Size(); i++)
   {
      tbnfi[i]->SetTimeStep(dt);
   }
   for (int i = 0; i <  tfnfi.Size(); i++)
   {
      tfnfi[i]->SetTimeStep(dt);
   }
   for (int i = 0; i < tbfnfi.Size(); i++)
   {
      tbfnfi[i]->SetTimeStep(dt);
   }
}

const BlockVector &BlockTimeDepNonlinearForm::ProlongateRate(
   const BlockVector &bdx) const
{
   MFEM_VERIFY(bdx.Size() == Width(), "invalid input BlockVector size");

   if (needs_prolongation)
   {
      aux3.Update(block_offsets);
      for (int s = 0; s < fes.Size(); s++)
      {
         if (P[s])
         {
            P[s]->Mult(bdx.GetBlock(s), aux3.GetBlock(s));
         }
         else
         {
            aux3.GetBlock(s) = bdx.GetBlock(s);
         }
      }
      aux3.SyncFromBlocks();
      return aux3;
   }
   return bdx;
}

void BlockTimeDepNonlinearForm::SetInitialSolution(const Vector &x0_)
{
   x0 = x0_;
   x.SetSize(x0.Size());
}

real_t BlockTimeDepNonlinearForm::GetEnergyBlocked(const BlockVector &bx,
                                                   const BlockVector &bdx) const
{
   Array<Array<int> *> vdofs(fes.Size());
   Array<Vector *> el_x(fes.Size());
   Array<Vector *> el_dx(fes.Size());
   Array<const Vector *> el_x_const(fes.Size());
   Array<const Vector *> el_dx_const(fes.Size());
   Array<const FiniteElement *> fe(fes.Size());
   ElementTransformation *T;
   Mesh *mesh = fes[0]->GetMesh();
   real_t energy = 0.0;

   for (int i=0; i<fes.Size(); ++i)
   {
      el_x_const[i] = el_x[i] = new Vector();
      el_dx_const[i] = el_dx[i] = new Vector();
      vdofs[i] = new Array<int>;
   }

   if (tdnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < tdnfi.Size(); k++)
      {
         if (tdnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *tdnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < fes[0]->GetNE(); ++i)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         T = fes[0]->GetElementTransformation(i);
         for (int s=0; s<fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetFE(i);
            fes[s]->GetElementVDofs(i, *vdofs[s], doftrans);
            bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
            doftrans.InvTransformPrimal(*el_x[s]);
            bdx.GetBlock(s).GetSubVector(*vdofs[s], *el_dx[s]);
            doftrans.InvTransformPrimal(*el_dx[s]);
         }

         for (int k = 0; k < tdnfi.Size(); ++k)
         {
            if (tdnfi_marker[k] &&
                (*tdnfi_marker[k])[attr-1] == 0) { continue; }

            energy += tdnfi[k]->GetElementEnergy(fe, *T, el_x_const, el_dx_const);
         }
      }
   }

   if (tbnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbnfi.Size(); k++)
      {
         if (tbnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      DofTransformation doftrans;
      for (int i = 0; i < mesh->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         T = fes[0]->GetBdrElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetBE(i);
            fes[s]->GetBdrElementVDofs(i, *(vdofs[s]), doftrans);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans.InvTransformPrimal(*el_x[s]);
            bdx.GetBlock(s).GetSubVector(*vdofs[s], *el_dx[s]);
            doftrans.InvTransformPrimal(*el_dx[s]);
         }

         for (int k = 0; k < tbnfi.Size(); k++)
         {
            if (tbnfi_marker[k] &&
                (*tbnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            energy += tbnfi[k]->GetElementEnergy(fe, *T, el_x_const, el_dx_const);
         }
      }
   }

   // free the allocated memory
   for (int i = 0; i < fes.Size(); ++i)
   {
      delete el_x[i];
      delete el_dx[i];
      delete vdofs[i];
   }

   if (tfnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from interior face terms");
   }

   if (tbfnfi.Size())
   {
      MFEM_ABORT("TODO: add energy contribution from boundary face terms");
   }

   return energy;
}

real_t BlockTimeDepNonlinearForm::GetEnergy(const Vector &dx) const
{
   add(x0,dt,dx,x);   // x = x0 + dt*dx

   BlockVector bx(x, block_trueOffsets);
   BlockVector bdx(const_cast<Vector&>(dx), block_trueOffsets);
   const BlockVector &pbx = Prolongate(bx);
   const BlockVector &pbdx = ProlongateRate(bdx);
   return GetEnergyBlocked(pbx, pbdx);
}

void BlockTimeDepNonlinearForm::MultBlocked(const BlockVector &bx,
                                            const BlockVector &bdx,
                                            BlockVector &by) const
{
   SetupCeed();
   Array<Array<int> *>vdofs(fes.Size());
   Array<Array<int> *>vdofs2(fes.Size());
   Array<Vector *> el_x(fes.Size());
   Array<Vector *> el_dx(fes.Size());
   Array<const Vector *> el_x_const(fes.Size());
   Array<const Vector *> el_dx_const(fes.Size());
   Array<Vector *> el_y(fes.Size());
   Array<const FiniteElement *> fe(fes.Size());
   Array<const FiniteElement *> fe2(fes.Size());
   ElementTransformation *T;
   std::vector<DofTransformation> doftrans(fes.Size());
   Mesh *mesh = fes[0]->GetMesh();

   by.UseDevice(true);
   by = 0.0;
   by.SyncToBlocks();
   for (int s=0; s<fes.Size(); ++s)
   {
      el_x_const[s] = el_x[s] = new Vector();
      el_dx_const[s] = el_dx[s] = new Vector();
      el_y[s] = new Vector();
      vdofs[s] = new Array<int>;
      vdofs2[s] = new Array<int>;
   }

   if (tdnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < tdnfi.Size(); k++)
      {
         if (CeedHandles(k)) { continue; }
         if (tdnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *tdnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      for (int i = 0; i < fes[0]->GetNE(); ++i)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         T = fes[0]->GetElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fes[s]->GetElementVDofs(i, *(vdofs[s]), doftrans[s]);
            fe[s] = fes[s]->GetFE(i);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
            bdx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_dx[s]);
            doftrans[s].InvTransformPrimal(*el_dx[s]);
         }

         for (int k = 0; k < tdnfi.Size(); ++k)
         {
            if (CeedHandles(k)) { continue; }
            if (tdnfi_marker[k] &&
                (*tdnfi_marker[k])[attr-1] == 0) { continue; }

            tdnfi[k]->AssembleElementVector(fe, *T,
                                            el_x_const, el_dx_const, el_y);

            for (int s=0; s<fes.Size(); ++s)
            {
               if (el_y[s]->Size() == 0) { continue; }
               doftrans[s].TransformDual(*el_y[s]);
               by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
            }
         }
      }
   }


   if (tbnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbnfi.Size(); k++)
      {
         if (tbnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         T = fes[0]->GetBdrElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fes[s]->GetBdrElementVDofs(i, *(vdofs[s]), doftrans[s]);
            fe[s] = fes[s]->GetBE(i);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
            bdx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_dx[s]);
            doftrans[s].InvTransformPrimal(*el_dx[s]);
         }

         for (int k = 0; k < tbnfi.Size(); k++)
         {
            if (tbnfi_marker[k] &&
                (*tbnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            tbnfi[k]->AssembleElementVector(fe, *T, el_x_const, el_dx_const, el_y);

            for (int s=0; s<fes.Size(); ++s)
            {
               if (el_y[s]->Size() == 0) { continue; }
               doftrans[s].TransformDual(*el_y[s]);
               by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
            }
         }
      }
   }


   if (tfnfi.Size())
   {
      FaceElementTransformations *tr;

      for (int i = 0; i < mesh->GetNumFaces(); ++i)
      {
         tr = mesh->GetInteriorFaceTransformations(i);
         if (tr != NULL)
         {
            for (int s=0; s<fes.Size(); ++s)
            {
               fe[s] = fes[s]->GetFE(tr->Elem1No);
               fe2[s] = fes[s]->GetFE(tr->Elem2No);

               fes[s]->GetElementVDofs(tr->Elem1No, *(vdofs[s]));
               fes[s]->GetElementVDofs(tr->Elem2No, *(vdofs2[s]));

               vdofs[s]->Append(*(vdofs2[s]));

               bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
               bdx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_dx[s]);
            }

            for (int k = 0; k < tfnfi.Size(); ++k)
            {

               tfnfi[k]->AssembleFaceVector(fe, fe2, *tr,
                                            el_x_const, el_dx_const, el_y);

               for (int s=0; s<fes.Size(); ++s)
               {
                  if (el_y[s]->Size() == 0) { continue; }
                  by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
               }
            }
         }
      }
   }

   if (tbfnfi.Size())
   {
      FaceElementTransformations *tr;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbfnfi.Size(); ++k)
      {
         if (tbfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); ++i)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); ++i)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations(i);
         if (tr != NULL)
         {
            for (int s=0; s<fes.Size(); ++s)
            {
               fe[s] = fes[s]->GetFE(tr->Elem1No);
               fe2[s] = fes[s]->GetFE(tr->Elem1No);

               fes[s]->GetElementVDofs(tr->Elem1No, *(vdofs[s]));
               bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
               bdx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_dx[s]);
            }

            for (int k = 0; k < tbfnfi.Size(); ++k)
            {
               if (tbfnfi_marker[k] &&
                   (*tbfnfi_marker[k])[bdr_attr-1] == 0) { continue; }

               tbfnfi[k]->AssembleFaceVector(fe, fe2, *tr,
                                             el_x_const, el_dx_const, el_y);

               for (int s=0; s<fes.Size(); ++s)
               {
                  if (el_y[s]->Size() == 0) { continue; }
                  by.GetBlock(s).AddElementVector(*(vdofs[s]), *el_y[s]);
               }
            }
         }
      }
   }

   for (int s=0; s<fes.Size(); ++s)
   {
      delete vdofs2[s];
      delete vdofs[s];
      delete el_y[s];
      delete el_x[s];
      delete el_dx[s];
   }

   by.SyncFromBlocks();

   // Domain integrators evaluated with libCEED
   bool ceed_used = false;
   for (int k = 0; k < ceed_ops.Size(); ++k)
   {
      if (ceed_ops[k])
      {
         ceed_ops[k]->AddMult(t, dt, bx, bdx, by);
         ceed_used = true;
      }
   }
   // 'by' may be an alias of the caller's vector, whose blocks are used on
   // the host: move the result to the host (no-op without a device).
   if (ceed_used) { by.HostReadWrite(); }
}

void BlockTimeDepNonlinearForm::Mult(const Vector &dx, Vector &y) const
{
   add(x0,dt,dx,x);   // x = x0 + dt*dx

   BlockVector bx(const_cast<Vector&>(x), block_trueOffsets);
   BlockVector bdx(const_cast<Vector&>(dx), block_trueOffsets);
   BlockVector by(y, block_trueOffsets);

   const BlockVector &pbx = Prolongate(bx);
   const BlockVector &pbdx = ProlongateRate(bdx);
   if (needs_prolongation)
   {
      aux2.Update(block_offsets);
   }
   BlockVector &pby = needs_prolongation ? aux2 : by;

   xs.Update(const_cast<BlockVector&>(pbx), block_offsets);
   dxs.Update(const_cast<BlockVector&>(pbdx), block_offsets);
   ys.Update(pby, block_offsets);

   MultBlocked(xs, dxs, ys);

   for (int s = 0; s < fes.Size(); s++)
   {
      if (cP[s])
      {
         cP[s]->MultTranspose(pby.GetBlock(s), by.GetBlock(s));
      }
      else if (needs_prolongation)
      {
         by.GetBlock(s) = pby.GetBlock(s);
      }
      by.GetBlock(s).SetSubVector(*ess_tdofs[s], 0.0);
   }
   // The blocks were written through aliases: update by and y
   by.SyncFromBlocks();
   by.SyncAliasMemory(y);
}

void BlockTimeDepNonlinearForm::GetBoundaryReaction(const Vector &dx,
                                                    Vector &r)
{
   // Release the essential dofs and restrict the integrators to the marker
   // entries equal to 1, then restore both.
   std::vector<Array<int>> ess_saved(fes.Size());
   for (int s = 0; s < fes.Size(); s++) { ess_saved[s].Swap(*ess_tdofs[s]); }
   {
      ReactionMarkers dm(tdnfi_marker), bm(tbnfi_marker), bfm(tbfnfi_marker);
      r.SetSize(Width());
      r = 0.0;
      Mult(dx, r);
   }
   for (int s = 0; s < fes.Size(); s++) { ess_saved[s].Swap(*ess_tdofs[s]); }
}

void BlockTimeDepNonlinearForm::GetBoundaryFlux(
   const Vector &dx, const Array<Array<int> *> &bdr_marker, Vector &flux)
{
   MFEM_VERIFY(bdr_marker.Size() == fes.Size(), "one marker per block");
   Vector r;
   GetBoundaryReaction(dx, r);
   flux.SetSize(r.Size());
   flux = 0.0;
   BlockVector br(r, block_trueOffsets), bflux(flux, block_trueOffsets);
   for (int s = 0; s < fes.Size(); s++)
   {
      if (!bdr_marker[s]) { continue; }
      NodalBoundaryFlux(*fes[s], *bdr_marker[s], br.GetBlock(s),
                        bflux.GetBlock(s));
   }
   bflux.SyncFromBlocks();
}

void BlockTimeDepNonlinearForm::ConservativeFlux(const Vector &dx,
                                                 DenseMatrix &flux)
{
   Vector r;
   GetBoundaryReaction(dx, r);
   BlockVector br(r, block_trueOffsets);

   int vdim = 0;
   for (int s = 0; s < fes.Size(); s++) { vdim += fes[s]->GetVDim(); }
   flux.SetSize(NumBdrAttributes(*fes[0]->GetMesh()), vdim);

   int col = 0;
   for (int s = 0; s < fes.Size(); s++)
   {
      BoundaryAttributeSums(*fes[s], br.GetBlock(s), flux, col);
      col += fes[s]->GetVDim();
   }
}

void BlockTimeDepNonlinearForm::ComputeGradientBlocked(const BlockVector &bx,
                                                       const BlockVector &bdx,
                                                       bool finalize) const
{
   SetupCeed();
   const int skip_zeros = 0;
   Array<Array<int> *> vdofs(fes.Size());
   Array<Array<int> *> vdofs2(fes.Size());
   Array<Vector *> el_x(fes.Size());
   Array<Vector *> el_dx(fes.Size());
   Array<const Vector *> el_x_const(fes.Size());
   Array<const Vector *> el_dx_const(fes.Size());
   Array2D<DenseMatrix *> elmats(fes.Size(), fes.Size());
   Array<const FiniteElement *>fe(fes.Size());
   Array<const FiniteElement *>fe2(fes.Size());
   ElementTransformation * T;
   std::vector<DofTransformation> doftrans(fes.Size());
   Mesh *mesh = fes[0]->GetMesh();

   for (int i=0; i<fes.Size(); ++i)
   {
      el_x_const[i] = el_x[i] = new Vector();
      el_dx_const[i] = el_dx[i] = new Vector();
      vdofs[i] = new Array<int>;
      vdofs2[i] = new Array<int>;
      for (int j=0; j<fes.Size(); ++j)
      {
         elmats(i,j) = new DenseMatrix();
      }
   }

   for (int i=0; i<fes.Size(); ++i)
   {
      for (int j=0; j<fes.Size(); ++j)
      {
         if (Grads(i,j) != NULL)
         {
            *Grads(i,j) = 0.0;
         }
         else
         {
            Grads(i,j) = new SparseMatrix(fes[i]->GetVSize(),
                                          fes[j]->GetVSize());
         }
      }
   }

   if (tdnfi.Size())
   {
      // Which attributes need to be processed?
      Array<int> attr_marker(mesh->attributes.Size() ?
                             mesh->attributes.Max() : 0);
      attr_marker = 0;
      for (int k = 0; k < tdnfi.Size(); k++)
      {
         if (CeedHandles(k)) { continue; }
         if (tdnfi_marker[k] == NULL)
         {
            attr_marker = 1;
            break;
         }
         Array<int> &marker = *tdnfi_marker[k];
         MFEM_ASSERT(marker.Size() == attr_marker.Size(),
                     "invalid marker for domain integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < attr_marker.Size(); i++)
         {
            attr_marker[i] |= marker[i];
         }
      }

      for (int i = 0; i < fes[0]->GetNE(); ++i)
      {
         const int attr = mesh->GetAttribute(i);
         if (attr_marker[attr-1] == 0) { continue; }

         T = fes[0]->GetElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetFE(i);
            fes[s]->GetElementVDofs(i, *vdofs[s], doftrans[s]);
            bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
            bdx.GetBlock(s).GetSubVector(*vdofs[s], *el_dx[s]);
            doftrans[s].InvTransformPrimal(*el_dx[s]);
         }

         for (int k = 0; k < tdnfi.Size(); ++k)
         {
            if (CeedHandles(k)) { continue; }
            if (tdnfi_marker[k] &&
                (*tdnfi_marker[k])[attr-1] == 0) { continue; }

            tdnfi[k]->AssembleElementGrad(fe, *T,
                                          el_x_const, el_dx_const, elmats);

            for (int j=0; j<fes.Size(); ++j)
            {
               for (int l=0; l<fes.Size(); ++l)
               {
                  if (elmats(j,l)->Height() == 0) { continue; }
                  TransformDual(doftrans[j], doftrans[l], *elmats(j,l));
                  Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                           *elmats(j,l), skip_zeros);
               }
            }
         }
      }
   }

   if (tbnfi.Size())
   {
      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbnfi.Size(); k++)
      {
         if (tbnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); i++)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); i++)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         T = fes[0]->GetBdrElementTransformation(i);
         for (int s = 0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetBE(i);
            fes[s]->GetBdrElementVDofs(i, *(vdofs[s]), doftrans[s]);
            bx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_x[s]);
            doftrans[s].InvTransformPrimal(*el_x[s]);
            bdx.GetBlock(s).GetSubVector(*(vdofs[s]), *el_dx[s]);
            doftrans[s].InvTransformPrimal(*el_dx[s]);
         }

         for (int k = 0; k < tbnfi.Size(); k++)
         {
            if (tbnfi_marker[k] &&
                (*tbnfi_marker[k])[bdr_attr-1] == 0) { continue; }

            tbnfi[k]->AssembleElementGrad(fe, *T,
                                          el_x_const, el_dx_const, elmats);

            for (int j=0; j<fes.Size(); ++j)
            {
               for (int l=0; l<fes.Size(); ++l)
               {
                  if (elmats(j,l)->Height() == 0) { continue; }
                  TransformDual(doftrans[j], doftrans[l], *elmats(j,l));
                  Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                           *elmats(j,l), skip_zeros);
               }
            }
         }
      }
   }

   if (tfnfi.Size())
   {
      FaceElementTransformations *tr;

      for (int i = 0; i < mesh->GetNumFaces(); ++i)
      {
         tr = mesh->GetInteriorFaceTransformations(i);
         if (tr == NULL) { continue; }

         for (int s=0; s < fes.Size(); ++s)
         {
            fe[s] = fes[s]->GetFE(tr->Elem1No);
            fe2[s] = fes[s]->GetFE(tr->Elem2No);

            fes[s]->GetElementVDofs(tr->Elem1No, *vdofs[s]);
            fes[s]->GetElementVDofs(tr->Elem2No, *vdofs2[s]);
            vdofs[s]->Append(*(vdofs2[s]));

            bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
            bdx.GetBlock(s).GetSubVector(*vdofs[s], *el_dx[s]);
         }

         for (int k = 0; k < tfnfi.Size(); ++k)
         {
            tfnfi[k]->AssembleFaceGrad(fe, fe2, *tr,
                                       el_x_const, el_dx_const, elmats);
            for (int j=0; j<fes.Size(); ++j)
            {
               for (int l=0; l<fes.Size(); ++l)
               {
                  if (elmats(j,l)->Height() == 0) { continue; }
                  Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                           *elmats(j,l), skip_zeros);
               }
            }
         }
      }
   }

   if (tbfnfi.Size())
   {
      FaceElementTransformations *tr;

      // Which boundary attributes need to be processed?
      Array<int> bdr_attr_marker(mesh->bdr_attributes.Size() ?
                                 mesh->bdr_attributes.Max() : 0);
      bdr_attr_marker = 0;
      for (int k = 0; k < tbfnfi.Size(); ++k)
      {
         if (tbfnfi_marker[k] == NULL)
         {
            bdr_attr_marker = 1;
            break;
         }
         Array<int> &bdr_marker = *tbfnfi_marker[k];
         MFEM_ASSERT(bdr_marker.Size() == bdr_attr_marker.Size(),
                     "invalid boundary marker for boundary face integrator #"
                     << k << ", counting from zero");
         for (int i = 0; i < bdr_attr_marker.Size(); ++i)
         {
            bdr_attr_marker[i] |= bdr_marker[i];
         }
      }

      for (int i = 0; i < mesh->GetNBE(); ++i)
      {
         const int bdr_attr = mesh->GetBdrAttribute(i);
         if (bdr_attr_marker[bdr_attr-1] == 0) { continue; }

         tr = mesh->GetBdrFaceTransformations(i);
         if (tr != NULL)
         {
            for (int s = 0; s < fes.Size(); ++s)
            {
               fe[s] = fes[s]->GetFE(tr->Elem1No);
               fe2[s] = fe[s];

               fes[s]->GetElementVDofs(tr->Elem1No, *vdofs[s]);
               bx.GetBlock(s).GetSubVector(*vdofs[s], *el_x[s]);
               bdx.GetBlock(s).GetSubVector(*vdofs[s], *el_dx[s]);
            }

            for (int k = 0; k < tbfnfi.Size(); ++k)
            {
               if (tbfnfi_marker[k] &&
                   (*tbfnfi_marker[k])[bdr_attr-1] == 0) { continue; }
               tbfnfi[k]->AssembleFaceGrad(fe, fe2, *tr,
                                           el_x_const, el_dx_const, elmats);
               for (int l=0; l<fes.Size(); ++l)
               {
                  for (int j=0; j<fes.Size(); ++j)
                  {
                     if (elmats(j,l)->Height() == 0) { continue; }
                     Grads(j,l)->AddSubMatrix(*vdofs[j], *vdofs[l],
                                              *elmats(j,l), skip_zeros);
                  }
               }
            }
         }
      }
   }

   if (finalize && !Grads(0,0)->Finalized())
   {
      for (int i=0; i<fes.Size(); ++i)
      {
         for (int j=0; j<fes.Size(); ++j)
         {
            Grads(i,j)->Finalize(skip_zeros);
         }
      }
   }

   for (int i=0; i<fes.Size(); ++i)
   {
      for (int j=0; j<fes.Size(); ++j)
      {
         delete elmats(i,j);
      }
      delete vdofs2[i];
      delete vdofs[i];
      delete el_x[i];
      delete el_dx[i];
   }
}

Operator &BlockTimeDepNonlinearForm::GetGradient(const Vector &dx) const
{
   add(x0,dt,dx,x);   // x = x0 + dt*dx

   if (use_ceed)
   {
      BlockVector bx(const_cast<Vector&>(x), block_trueOffsets);
      BlockVector bdx(const_cast<Vector&>(dx), block_trueOffsets);
      const BlockVector &pbx = Prolongate(bx);
      const BlockVector &pbdx = ProlongateRate(bdx);
      return CeedGradient(pbx, pbdx, P);
   }

   BlockVector bx(const_cast<Vector&>(x), block_trueOffsets);
   BlockVector bdx(const_cast<Vector&>(dx), block_trueOffsets);
   const BlockVector &pbx = Prolongate(bx);
   const BlockVector &pbdx = ProlongateRate(bdx);
   ComputeGradientBlocked(pbx,pbdx);

   Array2D<SparseMatrix *> mGrads(fes.Size(), fes.Size());
   mGrads = Grads;
   if (needs_prolongation)
   {
      for (int s1 = 0; s1 < fes.Size(); ++s1)
      {
         for (int s2 = 0; s2 < fes.Size(); ++s2)
         {
            delete cGrads(s1, s2);
            if (cP[s1] && cP[s2])
            {
               cGrads(s1, s2) = RAP(*cP[s1], *Grads(s1, s2), *cP[s2]);
            }
            else if (cP[s1])
            {
               cGrads(s1, s2) = TransposeMult(*cP[s1], *Grads(s1, s2));
            }
            else if (cP[s2])
            {
               cGrads(s1, s2) = mfem::Mult(*Grads(s1, s2), *cP[s2]);
            }
            else
            {
               cGrads(s1, s2) = NULL;
               continue;
            }
            mGrads(s1, s2) = cGrads(s1, s2);
         }
      }
   }

   for (int s = 0; s < fes.Size(); ++s)
   {
      for (int i = 0; i < ess_tdofs[s]->Size(); ++i)
      {
         for (int j = 0; j < fes.Size(); ++j)
         {
            if (s == j)
            {
               mGrads(s, s)->EliminateRowCol((*ess_tdofs[s])[i],
                                             Matrix::DIAG_ONE);
            }
            else
            {
               mGrads(s, j)->EliminateRow((*ess_tdofs[s])[i]);
               mGrads(j, s)->EliminateCol((*ess_tdofs[s])[i]);
            }
         }
      }
   }

   delete BlockGrad;
   BlockGrad = new BlockOperator(block_trueOffsets);
   for (int i = 0; i < fes.Size(); ++i)
   {
      for (int j = 0; j < fes.Size(); ++j)
      {
         BlockGrad->SetBlock(i, j, mGrads(i, j));
      }
   }
   return *BlockGrad;
}

void BlockTimeDepNonlinearForm::UseCeed(bool use)
{
   use_ceed = use;
   for (int k = 0; k < ceed_ops.Size(); k++) { delete ceed_ops[k]; }
   ceed_ops.SetSize(0);
   ceed_ready = false;
}

void BlockTimeDepNonlinearForm::SetupCeed() const
{
   if (!use_ceed || ceed_ready) { return; }
   ceed_ops.SetSize(tdnfi.Size());
   ceed_ops = nullptr;
   for (int k = 0; k < tdnfi.Size(); k++)
   {
      ceed::TimeDepIntegratorInfo info;
      if (!tdnfi[k]->GetCeedInfo(fes, info)) { continue; }
      ceed_ops[k] = new ceed::TimeDepOperator(fes, block_offsets, info,
                                              tdnfi_marker[k]);
   }
   ceed_ready = true;
}

bool BlockTimeDepNonlinearForm::HasCpuIntegrators() const
{
   for (int k = 0; k < tdnfi.Size(); k++)
   {
      if (!CeedHandles(k)) { return true; }
   }
   return tbnfi.Size() + tfnfi.Size() + tbfnfi.Size() > 0;
}

Operator &BlockTimeDepNonlinearForm::CeedGradient(
   const BlockVector &xs, const BlockVector &dxs,
   const Array<const Operator *> &prol) const
{
   SetupCeed();
   for (int k = 0; k < ceed_ops.Size(); k++)
   {
      if (ceed_ops[k]) { ceed_ops[k]->SetLinearizationPoint(t, dt, xs, dxs); }
   }
   delete ceed_cpu_grad;
   ceed_cpu_grad = nullptr;
   if (HasCpuIntegrators())
   {
      ComputeGradientBlocked(xs, dxs);
      ceed_cpu_grad = new BlockOperator(block_offsets);
      for (int i = 0; i < fes.Size(); ++i)
      {
         for (int j = 0; j < fes.Size(); ++j)
         {
            ceed_cpu_grad->SetBlock(i, j, Grads(i, j));
         }
      }
   }
   Array<const Array<int> *> ess(fes.Size());
   for (int s = 0; s < fes.Size(); s++) { ess[s] = ess_tdofs[s]; }
   delete ceed_grad;
   ceed_grad = new TimeDepCeedGradient(block_trueOffsets, block_offsets, prol,
                                       ceed_ops, ceed_cpu_grad, ess);
   return *ceed_grad;
}

TimeDepCeedGradient::TimeDepCeedGradient(
   const Array<int> &toff_, const Array<int> &loff_,
   const Array<const Operator *> &P_,
   const Array<ceed::TimeDepOperator *> &ops_,
   const Operator *cpu_, const Array<const Array<int> *> &ess_)
   : Operator(toff_.Last()), cpu(cpu_)
{
   toff = toff_;
   loff = loff_;
   P.SetSize(P_.Size());
   for (int s = 0; s < P.Size(); s++) { P[s] = P_[s]; }
   for (int k = 0; k < ops_.Size(); k++)
   {
      if (ops_[k]) { ops.Append(ops_[k]); }
   }
   for (int s = 0; s < ess_.Size(); s++)
   {
      if (!ess_[s]) { continue; }
      for (int i = 0; i < ess_[s]->Size(); i++)
      {
         ess.Append(toff[s] + (*ess_[s])[i]);
      }
   }
}

void TimeDepCeedGradient::Mult(const Vector &x, Vector &y) const
{
   // The prolongations and the assembled CPU part run on the host; the
   // libCEED operators move their data as needed. Sub-vectors are aliases, so
   // their memory is synchronized with the base vectors explicitly.
   xt.SetSize(x.Size());
   xt = x.HostRead();
   real_t *xth = xt.HostReadWrite();
   for (int i = 0; i < ess.Size(); i++) { xth[ess[i]] = 0.0; }
   xl.SetSize(loff.Last());
   xl.UseDevice(true);
   yl.SetSize(loff.Last());
   yl.UseDevice(true);
   xl.HostWrite();
   const int nb = toff.Size() - 1;
   for (int s = 0; s < nb; s++)
   {
      Vector xts(xt, toff[s], toff[s+1] - toff[s]);
      Vector xls(xl, loff[s], loff[s+1] - loff[s]);
      if (P.Size() && P[s]) { P[s]->Mult(xts, xls); }
      else { xls = xts; }
      xls.SyncAliasMemory(xl);
   }
   yl = 0.0;
   for (int k = 0; k < ops.Size(); k++) { ops[k]->AddMultJacobian(xl, yl); }
   yl.HostReadWrite();
   if (cpu) { cpu->AddMult(xl, yl); }
   y.HostWrite();
   for (int s = 0; s < nb; s++)
   {
      Vector yts(y, toff[s], toff[s+1] - toff[s]);
      Vector yls(yl, loff[s], loff[s+1] - loff[s]);
      yls.SyncMemory(yl);
      if (P.Size() && P[s]) { P[s]->MultTranspose(yls, yts); }
      else { yts = yls; }
      yts.SyncAliasMemory(y);
   }
   // Essential dofs: identity
   const real_t *xh = x.HostRead();
   real_t *yh = y.HostReadWrite();
   for (int i = 0; i < ess.Size(); i++) { yh[ess[i]] = xh[ess[i]]; }
}

BlockTimeDepNonlinearForm::~BlockTimeDepNonlinearForm()
{
   for (int k = 0; k < ceed_ops.Size(); k++) { delete ceed_ops[k]; }
   delete ceed_grad;
   delete ceed_cpu_grad;
   for (int i = 0; i < tdnfi.Size(); ++i)
   {
      delete tdnfi[i];
   }

   for (int i = 0; i < tbnfi.Size(); ++i)
   {
      delete tbnfi[i];
   }

   for (int i = 0; i < tfnfi.Size(); ++i)
   {
      delete tfnfi[i];
   }

   for (int i = 0; i < tbfnfi.Size(); ++i)
   {
      delete tbfnfi[i];
   }
}


// Evolution Constructor
Evolution::Evolution(TimeDepNonlinearForm &form_,
                     IterativeSolver &solver_)
   : TimeDependentOperator(form_.Width(), 0.0, IMPLICIT),
     form(&form_), solver(solver_)
{
   solver.SetOperator(*form);
}

// Solve time dependent problem
void Evolution::ImplicitSolve(const real_t dt, const Vector &u0,
                              Vector &dudt)
{
   form->SetTimeAndStep(t, dt);
   form->SetInitialSolution(u0);
   Vector zero;
   dudt = 0.0;
   solver.Mult(zero, dudt);
   if (compute_flux) { form->ConservativeFlux(dudt, bdr_flux); }
}

// Compute the rate at a given state: zero, or consistent with R(x,k) = 0
void Evolution::Mult(const Vector &x, Vector &k) const
{
   k = 0.0;
   if (!consistent_start) { return; }
   form->SetTimeAndStep(t, 0.0);   // state = x0 + 0*k = x
   form->SetInitialSolution(x);
   Vector zero;
   solver.Mult(zero, k);           // Newton; R is linear in k -> 1 iteration
   MFEM_VERIFY(solver.GetConverged(),
               "Evolution::Mult: consistent start did not converge. Is dR/drate "
               "singular (DAE, e.g. pressure) or does an integrator use dt in a "
               "coefficient (e.g. tau ~ 1/dt^2)?");
}


// BlockEvolution Constructor
BlockEvolution::BlockEvolution(BlockTimeDepNonlinearForm &bform_,
                               IterativeSolver &solver_)
   : TimeDependentOperator(bform_.Width(), 0.0, IMPLICIT),
     bform(&bform_), solver(solver_)
{
   solver.SetOperator(*bform);
}

// Solve time dependent problem
void BlockEvolution::ImplicitSolve(const real_t dt, const Vector &u0,
                                   Vector &dudt)
{
   bform->SetTimeAndStep(t, dt);
   bform->SetInitialSolution(u0);
   Vector zero;
   dudt = 0.0;
   solver.Mult(zero, dudt);
   if (compute_flux) { bform->ConservativeFlux(dudt, bdr_flux); }
}

// Compute the rate at a given state: zero, or consistent with R(x,k) = 0
void BlockEvolution::Mult(const Vector &x, Vector &k) const
{
   k = 0.0;
   if (!consistent_start) { return; }
   bform->SetTimeAndStep(t, 0.0);   // state = x0 + 0*k = x
   bform->SetInitialSolution(x);
   Vector zero;
   solver.Mult(zero, k);           // Newton; R is linear in k -> 1 iteration
   MFEM_VERIFY(solver.GetConverged(),
               "BlockEvolution::Mult: consistent start did not converge. Is dR/drate "
               "singular (DAE, e.g. pressure) or does an integrator use dt in a "
               "coefficient (e.g. tau ~ 1/dt^2)?");
}

}
