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

#include "mesh_headers.hpp"

#include <map>
#include <utility>

namespace mfem
{

Polyhedron::Polyhedron(int nf, const int *face_sizes,
                       const int *face_vertices, int attr)
   : Element(Geometry::POLYHEDRON)
{
   attribute = attr;
   SetFaces(nf, face_sizes, face_vertices);
}

void Polyhedron::SetFaces(int nf, const int *face_sizes,
                          const int *face_vertices)
{
   MFEM_VERIFY(nf >= 4, "Polyhedron: a polyhedron needs at least 4 faces, "
               "got " << nf);
   face_offsets.SetSize(nf+1);
   face_offsets[0] = 0;
   for (int f = 0; f < nf; f++)
   {
      const int n = face_sizes[f];
      MFEM_VERIFY(3 <= n && n <= 32, "Polyhedron: face " << f << " has " << n
                  << " vertices; faces must have 3 to 32 vertices");
      face_offsets[f+1] = face_offsets[f] + n;
   }
   indices.SetSize(0);
   face_lverts.SetSize(face_offsets[nf]);
   std::map<int, int> g2l;
   for (int k = 0; k < face_offsets[nf]; k++)
   {
      const int g = face_vertices[k];
      auto it = g2l.find(g);
      if (it == g2l.end())
      {
         it = g2l.emplace(g, indices.Size()).first;
         indices.Append(g);
      }
      face_lverts[k] = it->second;
   }
   MakeEdges();
}

void Polyhedron::MakeEdges()
{
   const int nf = GetNFaces();
   // directed edge (a, b) -> (face, number of uses)
   std::map<std::pair<int, int>, int> directed;
   edges.SetSize(0);
   for (int f = 0; f < nf; f++)
   {
      const int n = GetNFaceVertices(f);
      const int *fv = GetFaceVertices(f);
      for (int k = 0; k < n; k++)
      {
         for (int l = k+1; l < n; l++)
         {
            MFEM_VERIFY(fv[k] != fv[l], "Polyhedron: face " << f
                        << " repeats global vertex " << indices[fv[k]]);
         }
         const int a = fv[k], b = fv[(k+1) % n];
         MFEM_VERIFY(directed.find({a, b}) == directed.end(),
                     "Polyhedron: edge (" << indices[a] << ", " << indices[b]
                     << ") is traversed twice in the same direction: the "
                     "faces are not consistently oriented");
         directed[ {a, b}] = f;
         if (directed.find({b, a}) == directed.end())
         {
            edges.Append(a);
            edges.Append(b);
         }
      }
   }
   for (int e = 0; e < edges.Size()/2; e++)
   {
      MFEM_VERIFY(directed.find({edges[2*e+1], edges[2*e]}) != directed.end(),
                  "Polyhedron: edge (" << indices[edges[2*e]] << ", "
                  << indices[edges[2*e+1]] << ") belongs to only one face: "
                  "the faces do not form a closed surface");
   }
   // every directed edge was matched with its reverse, so every edge is in
   // exactly two faces
   MFEM_ASSERT((int) directed.size() == edges.Size(), "internal error");
}

void Polyhedron::GetFaces(Array<int> &face_sizes,
                          Array<int> &face_vertices) const
{
   const int nf = GetNFaces();
   face_sizes.SetSize(nf);
   for (int f = 0; f < nf; f++) { face_sizes[f] = GetNFaceVertices(f); }
   face_vertices.SetSize(face_lverts.Size());
   for (int k = 0; k < face_lverts.Size(); k++)
   {
      face_vertices[k] = indices[face_lverts[k]];
   }
}

void Polyhedron::SetVertices(const Array<int> &v)
{
   MFEM_VERIFY(v.Size() == indices.Size(), "Polyhedron::SetVertices: "
               "expected " << indices.Size() << " vertices, got " << v.Size()
               << "; use SetFaces() to change the polyhedron");
   indices = v;
}

void Polyhedron::SetVertices(const int *ind)
{
   for (int i = 0; i < indices.Size(); i++) { indices[i] = ind[i]; }
}

int Polyhedron::GetNFaces(int &nFaceVertices) const
{
   nFaceVertices = GetMaxNFaceVertices();
   return GetNFaces();
}

int Polyhedron::GetMaxNFaceVertices() const
{
   int m = 0;
   for (int f = 0; f < GetNFaces(); f++)
   {
      m = std::max(m, GetNFaceVertices(f));
   }
   return m;
}

void Polyhedron::Reverse()
{
   for (int f = 0; f < GetNFaces(); f++)
   {
      int *fv = face_lverts.GetData() + face_offsets[f];
      for (int i = 1, j = GetNFaceVertices(f)-1; i < j; i++, j--)
      {
         mfem::Swap(fv[i], fv[j]);
      }
   }
   MakeEdges();
}

Element *Polyhedron::Duplicate(Mesh *m) const
{
   Polyhedron *p = new Polyhedron;
   p->attribute = attribute;
   p->indices = indices;
   p->face_offsets = face_offsets;
   p->face_lverts = face_lverts;
   p->edges = edges;
   return p;
}

}
