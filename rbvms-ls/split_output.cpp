// This file is part of the RBVMS application. For more information and source
// code availability visit https://idoakkerman.github.io/
//
// RBVMS is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license.
//------------------------------------------------------------------------------

#include "split_output.hpp"

using namespace mfem;

namespace
{

using CubeFaces = Geometry::Constants<Geometry::CUBE>;

// Reference points of the split vertices of a quad (dim = 2) or hex (dim = 3):
// the element vertices, the face centers (3D only) and the element center.
IntegrationRule GetSplitPoints(int dim)
{
   const Geometry::Type geom = (dim == 2) ? Geometry::SQUARE : Geometry::CUBE;
   const IntegrationRule &verts = *Geometries.GetVertices(geom);
   const int nv = verts.GetNPoints();
   const int nf = (dim == 3) ? CubeFaces::NumFaces : 0;

   IntegrationRule points(nv + nf + 1);
   for (int i = 0; i < nv; i++) { points.IntPoint(i) = verts.IntPoint(i); }
   for (int f = 0; f < nf; f++)
   {
      real_t x[3] = {0.0, 0.0, 0.0};
      for (int j = 0; j < 4; j++)
      {
         const IntegrationPoint &v = verts.IntPoint(CubeFaces::FaceVert[f][j]);
         x[0] += 0.25*v.x;
         x[1] += 0.25*v.y;
         x[2] += 0.25*v.z;
      }
      points.IntPoint(nv + f).Set3(x);
   }
   points.IntPoint(nv + nf) = Geometries.GetCenter(geom);
   return points;
}

// Number of vertices of the simplex mesh of @a mesh
int GetNumSplitVertices(const Mesh &mesh)
{
   const int nf = (mesh.Dimension() == 3) ? mesh.GetNFaces() : 0;
   return mesh.GetNV() + nf + mesh.GetNE();
}

// Vertices in the simplex mesh of the split vertices of element @a e of
// @a mesh, in the order of GetSplitPoints()
void GetSplitVertices(const Mesh &mesh, int e, Array<int> &verts)
{
   mesh.GetElementVertices(e, verts);
   int offset = mesh.GetNV();
   if (mesh.Dimension() == 3)
   {
      Array<int> faces, orientations;
      mesh.GetElementFaces(e, faces, orientations);
      for (const int f : faces) { verts.Append(offset + f); }
      offset += mesh.GetNFaces();
   }
   verts.Append(offset + e);
}

} // namespace

Mesh mfem::MakeSplitSimplexMesh(const Mesh &mesh)
{
   const int dim = mesh.Dimension();
   const int sdim = mesh.SpaceDimension();
   MFEM_VERIFY(dim == 2 || dim == 3, "Only quad and hex meshes are supported.");
   const Geometry::Type geom = (dim == 2) ? Geometry::SQUARE : Geometry::CUBE;
   const int num_simplices = (dim == 2) ? 4 : 24;
   const int nv = GetNumSplitVertices(mesh);

   // Vertex positions
   const IntegrationRule points = GetSplitPoints(dim);
   DenseMatrix coords(sdim, nv), elem_coords;
   coords = 0.0;
   IsoparametricTransformation Tr;
   Array<int> v;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      MFEM_VERIFY(mesh.GetElementGeometry(e) == geom,
                  "Only quad and hex meshes are supported.");
      mesh.GetElementTransformation(e, &Tr);
      Tr.Transform(points, elem_coords);
      GetSplitVertices(mesh, e, v);
      for (int i = 0; i < v.Size(); i++)
      {
         for (int d = 0; d < sdim; d++) { coords(d, v[i]) = elem_coords(d, i); }
      }
   }

   Mesh simplex_mesh(dim, nv, num_simplices*mesh.GetNE(), 0, sdim);
   for (int i = 0; i < nv; i++) { simplex_mesh.AddVertex(coords.GetColumn(i)); }

   // Simplices, with a positive orientation
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      const int attr = mesh.GetAttribute(e);
      GetSplitVertices(mesh, e, v);
      const int center = v.Last();
      if (dim == 2)
      {
         for (int i = 0; i < 4; i++)
         {
            simplex_mesh.AddTriangle(v[i], v[(i+1)%4], center, attr);
         }
         continue;
      }
      for (int f = 0; f < CubeFaces::NumFaces; f++)
      {
         // The face vertices are counterclockwise seen from the outside
         const int *fv = CubeFaces::FaceVert[f];
         const int face_center = v[CubeFaces::NumVert + f];
         for (int i = 0; i < 4; i++)
         {
            simplex_mesh.AddTet(v[fv[(i+1)%4]], v[fv[i]], face_center, center,
                                attr);
         }
      }
   }
   simplex_mesh.FinalizeTopology(false);
   simplex_mesh.Finalize();
   return simplex_mesh;
}

SplitVisItOutput::SplitVisItOutput(const std::string &name, const Mesh &mesh_,
                                   const std::string &prefix_path)
   : mesh(mesh_), simplex_mesh(MakeSplitSimplexMesh(mesh_)),
     fec(1, mesh_.Dimension()), fes(&simplex_mesh, &fec),
     vdc(name, &simplex_mesh)
{
   vdc.SetPrefixPath(prefix_path);
}

#ifdef MFEM_USE_MPI
SplitVisItOutput::SplitVisItOutput(MPI_Comm comm, const std::string &name,
                                   const Mesh &mesh_,
                                   const std::string &prefix_path)
   : mesh(mesh_), simplex_mesh(MakeSplitSimplexMesh(mesh_)),
     fec(1, mesh_.Dimension()), fes(&simplex_mesh, &fec),
     vdc(comm, name, &simplex_mesh)
{
   vdc.SetPrefixPath(prefix_path);
}
#endif

void SplitVisItOutput::RegisterField(const std::string &name,
                                     const GridFunction &gf)
{
   MFEM_VERIFY(gf.FESpace()->GetMesh() == &mesh,
               "The field is not defined on the mesh of this output.");
   MFEM_VERIFY(gf.VectorDim() == 1, "Only scalar fields are supported.");
   fields.push_back({&gf, std::unique_ptr<GridFunction>(new GridFunction(&fes))});
   *fields.back().linear = 0.0;
   vdc.RegisterField(name, fields.back().linear.get());
}

void SplitVisItOutput::MapField(const Field &field) const
{
   // The dofs of the linear field are its values at the vertices
   const IntegrationRule points = GetSplitPoints(mesh.Dimension());
   Array<int> v;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      GetSplitVertices(mesh, e, v);
      for (int i = 0; i < v.Size(); i++)
      {
         (*field.linear)(v[i]) = field.split->GetValue(e, points.IntPoint(i));
      }
   }
}

void SplitVisItOutput::Save(int cycle, real_t time)
{
   for (const Field &field : fields) { MapField(field); }
   vdc.SetCycle(cycle);
   vdc.SetTime(time);
   vdc.Save();
}
