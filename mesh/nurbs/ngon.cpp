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

#include "ngon.hpp"
#include "../mesh.hpp"
#include "../polygon.hpp"
#include "../../general/text.hpp"
#include "mesh_ext.hpp"

#include <array>
#include <sstream>

namespace mfem
{

namespace nurbs
{

void SmoothingMatrix(const Vector &kl, real_t c, const Vector &kr, int p,
                     int k, DenseMatrix &E)
{
   MFEM_VERIFY(kl.Size() == p && kr.Size() == p, "SmoothingMatrix: need p "
               "knots on each side of the cut");
   MFEM_VERIFY(0 <= k && k <= p - 1, "SmoothingMatrix: invalid continuity "
               << k << " for degree " << p);
   // local knot vector: kl, c^(p-k), kr (relative to c)
   std::vector<real_t> t;
   for (int i = 0; i < p; i++)
   {
      MFEM_VERIFY(kl(i) < c, "SmoothingMatrix: left knot not below the cut");
      t.push_back(kl(i) - c);
   }
   for (int i = 0; i < p - k; i++) { t.push_back(0.0); }
   for (int i = 0; i < p; i++)
   {
      MFEM_VERIFY(kr(i) > c, "SmoothingMatrix: right knot not above the cut");
      t.push_back(kr(i) - c);
   }
   // C(i, j): coefficient of local B-spline i in terms of smooth function j;
   // the k+1 smooth functions are the local B-splines p-k-1 ... p-1.
   int n = static_cast<int>(t.size()) - p - 1;
   DenseMatrix C(n, k + 1);
   C = 0.0;
   for (int j = 0; j <= k; j++) { C(p - k - 1 + j, j) = 1.0; }
   for (int ins = 0; ins < k; ins++)
   {
      // insertion span: s = index of the last knot <= 0
      int s = 0;
      for (int i = 0; i < (int) t.size(); i++) { if (t[i] <= 0.0) { s = i; } }
      DenseMatrix Q(n + 1, k + 1);
      Q = 0.0;
      for (int i = 0; i <= n; i++)
      {
         real_t a;
         if (i <= s - p) { a = 1.0; }
         else if (i > s) { a = 0.0; }
         else
         {
            const real_t d = t[i + p] - t[i];
            a = (d > 0.0) ? (0.0 - t[i])/d : 0.0;
         }
         for (int j = 0; j <= k; j++)
         {
            real_t v = 0.0;
            if (i < n) { v += a*C(i, j); }
            if (i > 0) { v += (1.0 - a)*C(i - 1, j); }
            Q(i, j) = v;
         }
      }
      C = Q;
      n++;
      t.insert(t.begin() + s + 1, 0.0);
   }
   // the window p-k-1 ... p+k-1 (cut function at p-1)
   E.SetSize(2*k + 1, k + 1);
   for (int i = 0; i < 2*k + 1; i++)
   {
      for (int j = 0; j <= k; j++) { E(i, j) = C(p - k - 1 + i, j); }
   }
}

const char *NGonKindName(NGonKind k)
{
   switch (k)
   {
      case NGonKind::Corner: return "corner";
      case NGonKind::Extruded: return "extruded";
      case NGonKind::Pyramid: return "pyramid";
   }
   return "invalid";
}

NGonKind NGonKindFromName(const std::string &name)
{
   if (name == "corner") { return NGonKind::Corner; }
   if (name == "extruded") { return NGonKind::Extruded; }
   if (name == "pyramid") { return NGonKind::Pyramid; }
   MFEM_ABORT("unknown n-gon cell kind '" << name << "'");
   return NGonKind::Corner;
}

NGonData::NGonData(const Mesh &c) : cells(new Mesh(c))
{
   cell_patches.resize(cells->GetNE());
}

NGonData::NGonData(const NGonData &o)
   : cells(new Mesh(*o.cells)), ngons(o.ngons), composite(o.composite),
     cell_patches(o.cell_patches)
{
   o.patch_ngon.Copy(patch_ngon);
   o.patch_cell.Copy(patch_cell);
}

NGonData::~NGonData() { delete cells; }

int NGonData::Dimension() const { return cells->Dimension(); }

void NGonData::SetCellPatches(int e, const Array<int> &patches)
{
   patches.Copy(cell_patches[e]);
}

void NGonData::FinalizeMaps(int npatches)
{
   patch_ngon.SetSize(npatches);
   patch_ngon = -1;
   patch_cell.SetSize(npatches);
   patch_cell = -1;
   for (int e = 0; e < (int) cell_patches.size(); e++)
   {
      for (int p : cell_patches[e])
      {
         MFEM_VERIFY(0 <= p && p < npatches && patch_cell[p] < 0,
                     "invalid patches of cell " << e);
         patch_cell[p] = e;
      }
   }
   for (int i = 0; i < NumNGons(); i++)
   {
      for (int p : ngons[i].blocks) { patch_ngon[p] = i; }
   }
   for (int p = 0; p < npatches; p++)
   {
      MFEM_VERIFY(patch_cell[p] >= 0, "patch " << p << " belongs to no cell");
   }
}

// ---------------------------------------------------------------------------
// File sections of "MFEM NURBS mesh v1.3" (ngon/IMPLEMENTATION.md, section 5)

static int ElementDim(const Element *el)
{
   const Geometry::Type g = el->GetGeometryType();
   if (g == Geometry::POLYGON) { return 2; }
   if (g == Geometry::POLYHEDRON) { return 3; }
   return Geometry::Dimension[g];
}

static void ExpectIdent(std::istream &is, const char *ident)
{
   skip_comment_lines(is, '#');
   std::string s;
   is >> s;
   MFEM_VERIFY(s == ident, "NURBS mesh v1.3: expected '" << ident
               << "', found '" << s << "'");
}

void NGonData::Print(std::ostream &os) const
{
   const Mesh &m = *cells;
   const int dim = m.Dimension(), sdim = m.SpaceDimension();
   // element lines as in "MFEM mesh v1.4": <attr> <geometry> <vertices>,
   // POLYGON: <attr> 16 <n> <v_0> ..., POLYHEDRON: <attr> 17 <nf> <faces>
   os << "\nngon_user_topology\n" << dim << ' ' << sdim << '\n'
      << "elements\n" << m.GetNE() << '\n';
   for (int e = 0; e < m.GetNE(); e++) { Mesh::PrintElement(m.GetElement(e), os); }
   os << "boundary\n" << m.GetNBE() << '\n';
   for (int b = 0; b < m.GetNBE(); b++)
   {
      Mesh::PrintElement(m.GetBdrElement(b), os);
   }
   os << "vertices\n" << m.GetNV() << '\n';
   for (int i = 0; i < m.GetNV(); i++)
   {
      const real_t *x = m.GetVertex(i);
      for (int d = 0; d < sdim; d++) { os << (d ? " " : "") << x[d]; }
      os << '\n';
   }

   os << "\nngon_cell_patches\n" << cell_patches.size() << '\n';
   for (const Array<int> &cp : cell_patches)
   {
      os << cp.Size();
      for (int p : cp) { os << ' ' << p; }
      os << '\n';
   }

   os << "\nngon_cells\n" << ngons.size() << '\n';
   os << "# element kind continuity geometry nblocks blocks... nhalves\n"
      << "# half(block, dir)... ncuts (block0 dir0 block1 dir1)...\n";
   for (const NGonCell &c : ngons)
   {
      os << c.element << ' ' << NGonKindName(c.kind) << ' ' << c.continuity
         << ' ' << int(c.geom) << ' ' << c.blocks.Size();
      for (int b : c.blocks) { os << ' ' << b; }
      os << ' ' << c.nhalves;
      for (int h : c.half) { os << ' ' << h; }
      os << ' ' << c.cuts.size();
      for (const NGonCut &k : c.cuts)
      {
         os << ' ' << k.block[0] << ' ' << k.dir[0] << ' ' << k.block[1] << ' '
            << k.dir[1];
      }
      os << '\n';
   }

   os << "\ncomposite_interfaces\n" << composite.size() << '\n';
   os << "# user_face conforming|dg pyramid_base, then per side: npieces and\n"
      << "# per piece: patch normal_dir normal_side dir0 dir1 sgn0 sgn1 lo0 "
      "lo1 hi0 hi1\n";
   for (const CompositeInterface &I : composite)
   {
      os << I.user_face << ' ' << (I.conforming ? "conforming" : "dg") << ' '
         << int(I.pyramid_base);
      for (int s = 0; s < 2; s++)
      {
         os << "\n  " << I.side[s].size();
         for (const CompositePiece &q : I.side[s])
         {
            os << "  " << q.patch << ' ' << q.normal_dir << ' ' << q.normal_side
               << ' ' << q.dir[0] << ' ' << q.dir[1] << ' ' << q.sgn[0] << ' '
               << q.sgn[1] << ' ' << q.lo[0] << ' ' << q.lo[1] << ' ' << q.hi[0]
               << ' ' << q.hi[1];
         }
      }
      os << '\n';
   }
}

NGonData *NGonData::Load(std::istream &is)
{
   ExpectIdent(is, "ngon_user_topology");
   int dim, sdim;
   is >> dim >> sdim;
   MFEM_VERIFY(is.good() && 2 <= dim && dim <= 3 && dim <= sdim && sdim <= 3,
               "NURBS mesh v1.3: invalid 'ngon_user_topology'");
   Mesh m(dim, 0, 0, 0, sdim);
   ExpectIdent(is, "elements");
   int ne;
   is >> ne;
   MFEM_VERIFY(is.good() && ne > 0, "NURBS mesh v1.3: invalid elements");
   for (int e = 0; e < ne; e++)
   {
      Element *el = m.ReadElement(is);
      MFEM_VERIFY(is.good() && el && ElementDim(el) == dim,
                  "NURBS mesh v1.3: invalid user topology element " << e);
      m.AddElement(el);
   }
   ExpectIdent(is, "boundary");
   int nb;
   is >> nb;
   MFEM_VERIFY(is.good() && nb >= 0, "NURBS mesh v1.3: invalid boundary");
   for (int b = 0; b < nb; b++)
   {
      Element *el = m.ReadElement(is);
      MFEM_VERIFY(is.good() && el && ElementDim(el) == dim - 1,
                  "NURBS mesh v1.3: invalid user boundary element " << b);
      m.AddBdrElement(el);
   }
   ExpectIdent(is, "vertices");
   int nv;
   is >> nv;
   MFEM_VERIFY(is.good() && nv > 0, "NURBS mesh v1.3: invalid vertices");
   std::vector<real_t> x(sdim);
   for (int i = 0; i < nv; i++)
   {
      for (real_t &c : x) { is >> c; }
      m.AddVertex(x.data());
   }
   for (int e = 0; e < m.GetNE(); e++)
   {
      Array<int> v;
      m.GetElementVertices(e, v);
      for (int i : v)
      {
         MFEM_VERIFY(0 <= i && i < nv, "NURBS mesh v1.3: invalid vertex");
      }
   }
   for (int b = 0; b < m.GetNBE(); b++)
   {
      Array<int> v;
      m.GetBdrElementVertices(b, v);
      for (int i : v)
      {
         MFEM_VERIFY(0 <= i && i < nv, "NURBS mesh v1.3: invalid vertex");
      }
   }
   MFEM_VERIFY(!is.fail(), "NURBS mesh v1.3: invalid 'ngon_user_topology'");
   m.FinalizeTopology(false);

   std::unique_ptr<NGonData> nd(new NGonData(m));
   ExpectIdent(is, "ngon_cell_patches");
   int nc;
   is >> nc;
   MFEM_VERIFY(is.good() && nc == ne, "NURBS mesh v1.3: invalid "
               "'ngon_cell_patches'");
   for (int c = 0; c < nc; c++)
   {
      int n;
      is >> n;
      MFEM_VERIFY(is.good() && n > 0, "NURBS mesh v1.3: invalid "
                  "'ngon_cell_patches'");
      Array<int> cp(n);
      for (int &p : cp) { is >> p; }
      nd->SetCellPatches(c, cp);
   }

   ExpectIdent(is, "ngon_cells");
   int ng;
   is >> ng;
   MFEM_VERIFY(is.good() && ng >= 0, "NURBS mesh v1.3: invalid 'ngon_cells'");
   for (int g = 0; g < ng; g++)
   {
      skip_comment_lines(is, '#');
      NGonCell c;
      std::string kind;
      int geom, nbl, ncut;
      is >> c.element >> kind >> c.continuity >> geom >> nbl;
      MFEM_VERIFY(is.good() && 0 <= c.element && c.element < ne && nbl > 0,
                  "NURBS mesh v1.3: invalid n-gon cell " << g);
      c.kind = NGonKindFromName(kind);
      c.geom = Geometry::Type(geom);
      c.blocks.SetSize(nbl);
      for (int &b : c.blocks) { is >> b; }
      is >> c.nhalves;
      c.half.SetSize(nbl*dim);
      for (int &h : c.half)
      {
         is >> h;
         MFEM_VERIFY(-1 <= h && h < c.nhalves, "NURBS mesh v1.3: invalid "
                     "half in n-gon cell " << g);
      }
      is >> ncut;
      MFEM_VERIFY(is.good() && ncut >= 0, "NURBS mesh v1.3: invalid n-gon "
                  "cell " << g);
      c.cuts.resize(ncut);
      for (NGonCut &k : c.cuts)
      {
         is >> k.block[0] >> k.dir[0] >> k.block[1] >> k.dir[1];
         for (int s = 0; s < 2; s++)
         {
            MFEM_VERIFY(0 <= k.block[s] && k.block[s] < nbl && 0 <= k.dir[s]
                        && k.dir[s] < dim, "NURBS mesh v1.3: invalid cut in "
                        "n-gon cell " << g);
         }
      }
      MFEM_VERIFY(!is.fail(), "NURBS mesh v1.3: invalid n-gon cell " << g);
      nd->AddNGon(c);
   }

   ExpectIdent(is, "composite_interfaces");
   int ni;
   is >> ni;
   MFEM_VERIFY(is.good() && ni >= 0, "NURBS mesh v1.3: invalid "
               "'composite_interfaces'");
   for (int i = 0; i < ni; i++)
   {
      skip_comment_lines(is, '#');
      CompositeInterface I;
      std::string kind;
      int pb;
      is >> I.user_face >> kind >> pb;
      MFEM_VERIFY(kind == "conforming" || kind == "dg", "NURBS mesh v1.3: "
                  "invalid composite interface " << i);
      I.conforming = (kind == "conforming");
      I.pyramid_base = (pb != 0);
      for (int s = 0; s < 2; s++)
      {
         int n;
         is >> n;
         MFEM_VERIFY(is.good() && n > 0, "NURBS mesh v1.3: invalid composite "
                     "interface " << i);
         I.side[s].resize(n);
         for (CompositePiece &q : I.side[s])
         {
            is >> q.patch >> q.normal_dir >> q.normal_side >> q.dir[0]
               >> q.dir[1] >> q.sgn[0] >> q.sgn[1] >> q.lo[0] >> q.lo[1]
               >> q.hi[0] >> q.hi[1];
         }
      }
      MFEM_VERIFY(!is.fail(), "NURBS mesh v1.3: invalid composite interface "
                  << i);
      nd->AddComposite(I);
   }
   return nd.release();
}

void NGonData::Verify(const MeshExtension &mext) const
{
   const int dim = mext.Dimension();
   const int np = mext.NumPatches();
   MFEM_VERIFY(Dimension() == dim, "n-gon data: dimension mismatch");
   for (int g = 0; g < NumNGons(); g++)
   {
      const NGonCell &c = ngons[g];
      MFEM_VERIFY(c.half.Size() == c.blocks.Size()*dim, "n-gon cell " << g
                  << ": invalid halves");
      // the directions carrying the same half: same knot class, same
      // orientation (corner -> cut)
      std::vector<ClassDirection> hd(c.nhalves);
      std::vector<bool> seen(c.nhalves, false);
      for (int b = 0; b < c.blocks.Size(); b++)
      {
         MFEM_VERIFY(0 <= c.blocks[b] && c.blocks[b] < np, "n-gon cell " << g
                     << ": invalid patch " << c.blocks[b]);
         for (int d = 0; d < dim; d++)
         {
            const int h = c.Half(b, d, dim);
            if (h < 0) { continue; }
            const ClassDirection cd = mext.PatchDirection(c.blocks[b], d);
            if (!seen[h]) { hd[h] = cd; seen[h] = true; continue; }
            MFEM_VERIFY(hd[h].kclass == cd.kclass &&
                        hd[h].reversed == cd.reversed, "n-gon cell " << g
                        << ": the blocks carrying half " << h << " do not "
                        "have the same knots");
         }
      }
      for (const NGonCut &k : c.cuts)
      {
         for (int s = 0; s < 2; s++)
         {
            MFEM_VERIFY(c.Half(k.block[s], k.dir[s], dim) >= 0, "n-gon cell "
                        << g << ": a cut direction carries no half");
         }
      }
   }
   for (int i = 0; i < NumComposite(); i++)
   {
      for (int s = 0; s < 2; s++)
      {
         for (const CompositePiece &q : composite[i].side[s])
         {
            bool ok = (0 <= q.patch && q.patch < np && 0 <= q.normal_dir &&
                       q.normal_dir < dim && 0 <= q.normal_side &&
                       q.normal_side <= 1);
            for (int a = 0; a < dim - 1; a++)
            {
               ok = ok && 0 <= q.dir[a] && q.dir[a] < dim &&
                    q.dir[a] != q.normal_dir && std::abs(q.sgn[a]) == 1 &&
                    0.0 <= q.lo[a] && q.lo[a] < q.hi[a] && q.hi[a] <= 1.0;
            }
            MFEM_VERIFY(ok, "composite interface " << i << ": invalid piece");
         }
      }
   }
}

bool NGonData::HasDGComposite() const
{
   for (const CompositeInterface &c : composite)
   {
      if (!c.conforming) { return true; }
   }
   return false;
}

bool NGonData::NeedsSmoothSpace() const
{
   if (!ngons.empty()) { return true; }
   for (const CompositeInterface &c : composite)
   {
      if (c.conforming) { return true; }
   }
   return false;
}

void NGonData::MakeDG()
{
   ngons.clear();
   for (CompositeInterface &c : composite) { c.conforming = false; }
   patch_ngon = -1;
}

std::string NGonData::DGFallbackNote() const
{
   std::ostringstream os;
   int n = 0;
   for (const CompositeInterface &c : composite)
   {
      if (c.conforming) { continue; }
      os << (n++ ? ", " : "") << c.user_face;
      if (c.pyramid_base) { os << " (pyramid base)"; }
   }
   if (n == 0) { return std::string(); }
   std::ostringstream note;
   note << "Note: " << n << " NURBS n-gon interface" << (n > 1 ? "s" : "")
        << " fell back to DG coupling (user " << (Dimension() == 2 ? "edges" :
                                                  "faces")
        << " " << os.str() << "); in H1 this is a stopgap, not the desired "
        "result, and needs further research.";
   return note.str();
}

} // namespace nurbs

} // namespace mfem
