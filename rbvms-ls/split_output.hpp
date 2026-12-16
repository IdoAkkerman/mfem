// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#ifndef RBVMS_LS_SPLIT_OUTPUT_HPP
#define RBVMS_LS_SPLIT_OUTPUT_HPP

#include "mfem.hpp"

#include <memory>
#include <string>
#include <vector>

namespace mfem
{

/** Mesh of the simplices of the split linear elements on the quad or hex mesh
    @a mesh: 4 triangles per quad, around its center, or 24 tets per hex (see
    SplitLinearFiniteElement).

    The vertices are the vertices of @a mesh, then the face centers (3D only)
    and then the element centers. The simplices of element e are numbered
    consecutively, starting from 4*e or 24*e, and have its attribute. There are
    no boundary elements.

    The vertices are placed with the element transformations, so NURBS and
    curved meshes are supported, but the simplices are straight-sided. On a
    coarse, strongly curved mesh some of them can be inverted; MFEM then prints
    a warning. Periodic meshes are not supported, because their vertices do not
    have a unique position. A ParMesh gives the simplices of the local elements. */
Mesh MakeSplitSimplexMesh(const Mesh &mesh);

/** VisIt output of scalar fields in a split linear space
    (H1Split_FECollection or H1SplitReduced_FECollection).

    VisIt does not know the split collections. A split field is linear on each
    simplex of the element split, so this class writes it, without
    approximation, as a standard linear H1 field on the mesh of these simplices
    (MakeSplitSimplexMesh()). */
class SplitVisItOutput
{
private:
   /// A registered split field and its linear field on the simplex mesh
   struct Field
   {
      const GridFunction *split;
      std::unique_ptr<GridFunction> linear;
   };

   const Mesh &mesh;
   Mesh simplex_mesh;
   H1_FECollection fec;
   FiniteElementSpace fes;
   std::vector<Field> fields;
   VisItDataCollection vdc;

   /// Set the linear field from the split field
   void MapField(Field &field);

public:
   /** Serial output of fields on @a mesh_, in the collection @a name in the
       directory @a prefix_path. The mesh must outlive this object and not
       change. */
   SplitVisItOutput(const std::string &name, const Mesh &mesh_,
                    const std::string &prefix_path);

#ifdef MFEM_USE_MPI
   /** Parallel output: each rank of @a comm writes the fields on its own local
       mesh @a mesh_, e.g. a ParMesh. Vertices shared between ranks are written
       by each of them. */
   SplitVisItOutput(MPI_Comm comm, const std::string &name, const Mesh &mesh_,
                    const std::string &prefix_path);
#endif

   // The members point to each other
   SplitVisItOutput(const SplitVisItOutput &) = delete;
   SplitVisItOutput &operator=(const SplitVisItOutput &) = delete;

   /** Add the scalar split field @a gf to the output. It must outlive this
       object; its values are read in Save(). Only fields in a split space are
       written exactly: any other field is interpolated at the vertices of the
       simplices. */
   void RegisterField(const std::string &name, const GridFunction &gf);

   /// Write the current values of all registered fields
   void Save(int cycle, real_t time);

   /// The collection that is written, e.g. to change the output precision
   VisItDataCollection &GetDataCollection() { return vdc; }
};

} // namespace mfem

#endif
