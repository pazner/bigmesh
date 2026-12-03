// Copyright (c) 2010-2024, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

// Implementation of data type mesh

#include "mesh.hpp"
#include "point.hpp"
#include "segment.hpp"
#include "quadrilateral.hpp"
#include "triangle.hpp"
#include "tetrahedron.hpp"
#include "hexahedron.hpp"
#include "wedge.hpp"
#include "pyramid.hpp"

#include "sort_pairs.hpp"
#include "text.hpp"
// #include "tic_toc.hpp"

#include "zstr.hpp"

#include <sstream>
#include <fstream>
#include <limits>
#include <cmath>
#include <cstring>
#include <ctime>
#include <functional>

// Include the METIS header, if using version 5. If using METIS 4, the needed
// declarations are inlined below, i.e. no header is needed.
#include "metis.h"

using namespace std;

namespace mfem
{

//// SFC Ordering //////////////////////////////////////////////////////////////

static int64_t sgn(int64_t x)
{
   return (x < 0) ? -1 : (x > 0) ? 1 : 0;
}

static void HilbertSfc2D(int64_t x, int64_t y, int64_t ax, int64_t ay,
                         int64_t bx, int64_t by,
                         Array<int64_t> &coords)
{
   int64_t w = std::abs(ax + ay);
   int64_t h = std::abs(bx + by);

   int64_t dax = sgn(ax), day = sgn(ay); // unit major direction ("right")
   int64_t dbx = sgn(bx), dby = sgn(by); // unit orthogonal direction ("up")

   if (h == 1) // trivial row fill
   {
      for (int64_t i = 0; i < w; i++, x += dax, y += day)
      {
         coords.Append(x);
         coords.Append(y);
      }
      return;
   }
   if (w == 1) // trivial column fill
   {
      for (int64_t i = 0; i < h; i++, x += dbx, y += dby)
      {
         coords.Append(x);
         coords.Append(y);
      }
      return;
   }

   int64_t ax2 = ax/2, ay2 = ay/2;
   int64_t bx2 = bx/2, by2 = by/2;

   int64_t w2 = std::abs(ax2 + ay2);
   int64_t h2 = std::abs(bx2 + by2);

   if (2*w > 3*h) // long case: split in two parts only
   {
      if ((w2 & 0x1) && (w > 2))
      {
         ax2 += dax, ay2 += day; // prefer even steps
      }

      HilbertSfc2D(x, y, ax2, ay2, bx, by, coords);
      HilbertSfc2D(x+ax2, y+ay2, ax-ax2, ay-ay2, bx, by, coords);
   }
   else // standard case: one step up, one long horizontal step, one step down
   {
      if ((h2 & 0x1) && (h > 2))
      {
         bx2 += dbx, by2 += dby; // prefer even steps
      }

      HilbertSfc2D(x, y, bx2, by2, ax2, ay2, coords);
      HilbertSfc2D(x+bx2, y+by2, ax, ay, bx-bx2, by-by2, coords);
      HilbertSfc2D(x+(ax-dax)+(bx2-dbx), y+(ay-day)+(by2-dby),
                   -bx2, -by2, -(ax-ax2), -(ay-ay2), coords);
   }
}

static void HilbertSfc3D(int64_t x, int64_t y, int64_t z,
                         int64_t ax, int64_t ay, int64_t az,
                         int64_t bx, int64_t by, int64_t bz,
                         int64_t cx, int64_t cy, int64_t cz,
                         Array<int64_t> &coords)
{
   int64_t w = std::abs(ax + ay + az);
   int64_t h = std::abs(bx + by + bz);
   int64_t d = std::abs(cx + cy + cz);

   int64_t dax = sgn(ax), day = sgn(ay), daz = sgn(az); // unit major dir ("right")
   int64_t dbx = sgn(bx), dby = sgn(by),
           dbz = sgn(bz); // unit ortho dir ("forward")
   int64_t dcx = sgn(cx), dcy = sgn(cy), dcz = sgn(cz); // unit ortho dir ("up")

   // trivial row/column fills
   if (h == 1 && d == 1)
   {
      for (int64_t i = 0; i < w; i++, x += dax, y += day, z += daz)
      {
         coords.Append(x);
         coords.Append(y);
         coords.Append(z);
      }
      return;
   }
   if (w == 1 && d == 1)
   {
      for (int64_t i = 0; i < h; i++, x += dbx, y += dby, z += dbz)
      {
         coords.Append(x);
         coords.Append(y);
         coords.Append(z);
      }
      return;
   }
   if (w == 1 && h == 1)
   {
      for (int64_t i = 0; i < d; i++, x += dcx, y += dcy, z += dcz)
      {
         coords.Append(x);
         coords.Append(y);
         coords.Append(z);
      }
      return;
   }

   int64_t ax2 = ax/2, ay2 = ay/2, az2 = az/2;
   int64_t bx2 = bx/2, by2 = by/2, bz2 = bz/2;
   int64_t cx2 = cx/2, cy2 = cy/2, cz2 = cz/2;

   int64_t w2 = std::abs(ax2 + ay2 + az2);
   int64_t h2 = std::abs(bx2 + by2 + bz2);
   int64_t d2 = std::abs(cx2 + cy2 + cz2);

   // prefer even steps
   if ((w2 & 0x1) && (w > 2))
   {
      ax2 += dax, ay2 += day, az2 += daz;
   }
   if ((h2 & 0x1) && (h > 2))
   {
      bx2 += dbx, by2 += dby, bz2 += dbz;
   }
   if ((d2 & 0x1) && (d > 2))
   {
      cx2 += dcx, cy2 += dcy, cz2 += dcz;
   }

   // wide case, split in w only
   if ((2*w > 3*h) && (2*w > 3*d))
   {
      HilbertSfc3D(x, y, z,
                   ax2, ay2, az2,
                   bx, by, bz,
                   cx, cy, cz, coords);

      HilbertSfc3D(x+ax2, y+ay2, z+az2,
                   ax-ax2, ay-ay2, az-az2,
                   bx, by, bz,
                   cx, cy, cz, coords);
   }
   // do not split in d
   else if (3*h > 4*d)
   {
      HilbertSfc3D(x, y, z,
                   bx2, by2, bz2,
                   cx, cy, cz,
                   ax2, ay2, az2, coords);

      HilbertSfc3D(x+bx2, y+by2, z+bz2,
                   ax, ay, az,
                   bx-bx2, by-by2, bz-bz2,
                   cx, cy, cz, coords);

      HilbertSfc3D(x+(ax-dax)+(bx2-dbx),
                   y+(ay-day)+(by2-dby),
                   z+(az-daz)+(bz2-dbz),
                   -bx2, -by2, -bz2,
                   cx, cy, cz,
                   -(ax-ax2), -(ay-ay2), -(az-az2), coords);
   }
   // do not split in h
   else if (3*d > 4*h)
   {
      HilbertSfc3D(x, y, z,
                   cx2, cy2, cz2,
                   ax2, ay2, az2,
                   bx, by, bz, coords);

      HilbertSfc3D(x+cx2, y+cy2, z+cz2,
                   ax, ay, az,
                   bx, by, bz,
                   cx-cx2, cy-cy2, cz-cz2, coords);

      HilbertSfc3D(x+(ax-dax)+(cx2-dcx),
                   y+(ay-day)+(cy2-dcy),
                   z+(az-daz)+(cz2-dcz),
                   -cx2, -cy2, -cz2,
                   -(ax-ax2), -(ay-ay2), -(az-az2),
                   bx, by, bz, coords);
   }
   // regular case, split in all w/h/d
   else
   {
      HilbertSfc3D(x, y, z,
                   bx2, by2, bz2,
                   cx2, cy2, cz2,
                   ax2, ay2, az2, coords);

      HilbertSfc3D(x+bx2, y+by2, z+bz2,
                   cx, cy, cz,
                   ax2, ay2, az2,
                   bx-bx2, by-by2, bz-bz2, coords);

      HilbertSfc3D(x+(bx2-dbx)+(cx-dcx),
                   y+(by2-dby)+(cy-dcy),
                   z+(bz2-dbz)+(cz-dcz),
                   ax, ay, az,
                   -bx2, -by2, -bz2,
                   -(cx-cx2), -(cy-cy2), -(cz-cz2), coords);

      HilbertSfc3D(x+(ax-dax)+bx2+(cx-dcx),
                   y+(ay-day)+by2+(cy-dcy),
                   z+(az-daz)+bz2+(cz-dcz),
                   -cx, -cy, -cz,
                   -(ax-ax2), -(ay-ay2), -(az-az2),
                   bx-bx2, by-by2, bz-bz2, coords);

      HilbertSfc3D(x+(ax-dax)+(bx2-dbx),
                   y+(ay-day)+(by2-dby),
                   z+(az-daz)+(bz2-dbz),
                   -bx2, -by2, -bz2,
                   cx2, cy2, cz2,
                   -(ax-ax2), -(ay-ay2), -(az-az2), coords);
   }
}

void GridSfcOrdering2D(int64_t width, int64_t height, Array<int64_t> &coords)
{
   coords.SetSize(0);
   coords.Reserve(2*width*height);

   if (width >= height)
   {
      HilbertSfc2D(0, 0, width, 0, 0, height, coords);
   }
   else
   {
      HilbertSfc2D(0, 0, 0, height, width, 0, coords);
   }
}

void GridSfcOrdering3D(int64_t width, int64_t height, int64_t depth,
                       Array<int64_t> &coords)
{
   coords.SetSize(0);
   coords.Reserve(3*width*height*depth);

   if (width >= height && width >= depth)
   {
      HilbertSfc3D(0, 0, 0,
                   width, 0, 0,
                   0, height, 0,
                   0, 0, depth, coords);
   }
   else if (height >= width && height >= depth)
   {
      HilbertSfc3D(0, 0, 0,
                   0, height, 0,
                   width, 0, 0,
                   0, 0, depth, coords);
   }
   else // depth >= width && depth >= height
   {
      HilbertSfc3D(0, 0, 0,
                   0, 0, depth,
                   width, 0, 0,
                   0, height, 0, coords);
   }
}

Mesh::~Mesh()
{
   for (int64_t i = 0; i < NumOfElements; ++i) { delete elements[i]; }
   for (int64_t i = 0; i < NumOfBdrElements; ++i) { delete boundary[i]; }
}

Mesh::Mesh(Mesh &&other) : Mesh(other.Dim)
{
   spaceDim = other.spaceDim;
   std::swap(NumOfVertices, other.NumOfVertices);
   std::swap(NumOfElements, other.NumOfElements);
   std::swap(NumOfBdrElements, other.NumOfBdrElements);
   Swap(vertices, other.vertices);
   Swap(elements, other.elements);
   Swap(boundary, other.boundary);
   Swap(boundary_owner, other.boundary_owner);
   cell_neighbors = std::move(other.cell_neighbors);
   has_simplices = other.has_simplices;
   generate_boundary_before_marking = other.generate_boundary_before_marking;
   attribute_sets = std::move(other.attribute_sets);
   bdr_attribute_sets = std::move(other.bdr_attribute_sets);
}

template<typename T>
static void CheckEnlarge(Array<T> &array, int64_t size)
{
   if (size >= array.Size()) { array.SetSize(size + 1); }
}

int64_t Mesh::AddVertex(const real_t *coords)
{
   CheckEnlarge(vertices, NumOfVertices);
   vertices[NumOfVertices].SetCoords(spaceDim, coords);
   return NumOfVertices++;
}

int64_t Mesh::AddQuad(const int64_t *vi, int64_t attr)
{
   CheckEnlarge(elements, NumOfElements);
   elements[NumOfElements] = new Quadrilateral(vi, attr);
   return NumOfElements++;
}

int64_t Mesh::AddHex(const int64_t *vi, int64_t attr)
{
   CheckEnlarge(elements, NumOfElements);
   elements[NumOfElements] = new Hexahedron(vi, attr);
   return NumOfElements++;
}

int64_t Mesh::AddTet(const int64_t *vi, int64_t attr)
{
   CheckEnlarge(elements, NumOfElements);
   elements[NumOfElements] = new Tetrahedron(vi, attr);
   return NumOfElements++;
}

int64_t Mesh::AddWedge(const int64_t *vi, int64_t attr)
{
   CheckEnlarge(elements, NumOfElements);
   elements[NumOfElements] = new Wedge(vi, attr);
   return NumOfElements++;
}

int64_t Mesh::AddPyramid(const int64_t *vi, int64_t attr)
{
   CheckEnlarge(elements, NumOfElements);
   elements[NumOfElements] = new Pyramid(vi, attr);
   return NumOfElements++;
}

void Mesh::AddHexAsTets(const int64_t *vi, int64_t attr)
{
   static const int64_t hex_to_tet[6][4] =
   {
      { 0, 1, 2, 6 }, { 0, 5, 1, 6 }, { 0, 4, 5, 6 },
      { 0, 2, 3, 6 }, { 0, 3, 7, 6 }, { 0, 7, 4, 6 }
   };
   int64_t ti[4];

   for (int64_t i = 0; i < 6; i++)
   {
      for (int64_t j = 0; j < 4; j++)
      {
         ti[j] = vi[hex_to_tet[i][j]];
      }
      AddTet(ti, attr);
   }
}

void Mesh::AddHexAsWedges(const int64_t *vi, int64_t attr)
{
   static const int64_t hex_to_wdg[2][6] =
   {
      { 0, 1, 2, 4, 5, 6 }, { 0, 2, 3, 4, 6, 7 }
   };
   int64_t ti[6];

   for (int64_t i = 0; i < 2; i++)
   {
      for (int64_t j = 0; j < 6; j++)
      {
         ti[j] = vi[hex_to_wdg[i][j]];
      }
      AddWedge(ti, attr);
   }
}

void Mesh::AddHexAsPyramids(const int64_t *vi, int64_t attr)
{
   static const int64_t hex_to_pyr[6][5] =
   {
      { 0, 1, 2, 3, 8 }, { 0, 4, 5, 1, 8 }, { 1, 5, 6, 2, 8 },
      { 2, 6, 7, 3, 8 }, { 3, 7, 4, 0, 8 }, { 7, 6, 5, 4, 8 }
   };
   int64_t ti[5];

   for (int64_t i = 0; i < 6; i++)
   {
      for (int64_t j = 0; j < 5; j++)
      {
         ti[j] = vi[hex_to_pyr[i][j]];
      }
      AddPyramid(ti, attr);
   }
}

int64_t Mesh::AddBdrElement(Element *elem)
{
   CheckEnlarge(boundary, NumOfBdrElements);
   boundary[NumOfBdrElements] = elem;
   return NumOfBdrElements++;
}

int64_t Mesh::AddBdrTriangle(const int64_t *vi, int64_t attr)
{
   CheckEnlarge(boundary, NumOfBdrElements);
   boundary[NumOfBdrElements] = new Triangle(vi, attr);
   return NumOfBdrElements++;
}

int64_t Mesh::AddBdrQuad(const int64_t *vi, int64_t attr)
{
   CheckEnlarge(boundary, NumOfBdrElements);
   boundary[NumOfBdrElements] = new Quadrilateral(vi, attr);
   return NumOfBdrElements++;
}

void Mesh::AddBdrQuadAsTriangles(const int64_t *vi, int64_t attr)
{
   static const int64_t quad_to_tri[2][3] = { { 0, 1, 2 }, { 0, 2, 3 } };
   int64_t ti[3];

   for (int64_t i = 0; i < 2; i++)
   {
      for (int64_t j = 0; j < 3; j++)
      {
         ti[j] = vi[quad_to_tri[i][j]];
      }
      AddBdrTriangle(ti, attr);
   }
}

int64_t Mesh::AddBdrPoint(int64_t v, int64_t attr)
{
   CheckEnlarge(boundary, NumOfBdrElements);
   boundary[NumOfBdrElements] = new Point(&v, attr);
   return NumOfBdrElements++;
}

real_t Mesh::GetLength(int64_t i, int64_t j) const
{
   const real_t *vi = vertices[i]();
   const real_t *vj = vertices[j]();
   real_t length = 0.;

   for (int64_t k = 0; k < spaceDim; k++)
   {
      length += (vi[k]-vj[k])*(vi[k]-vj[k]);
   }

   return sqrt(length);
}

void Mesh::MarkForRefinement()
{
   if (has_simplices)
   {
      if (Dim == 2)
      {
         MarkTriMeshForRefinement();
      }
      else if (Dim == 3)
      {
         DSTable v_to_v(NumOfVertices);
         for (const auto el : elements)
         {
            const int64_t *v = el->GetVertices();
            for (int j = 0; j < el->GetNEdges(); ++j)
            {
               const int64_t *edge = el->GetEdgeVertices(j);
               v_to_v.Push(v[edge[0]], v[edge[1]]);
            }
         }
         MarkTetMeshForRefinement(v_to_v);
      }
   }
}

void Mesh::MarkTriMeshForRefinement()
{
   // Mark the longest triangle edge by rotating the indices so that
   // vertex 0 - vertex 1 is the longest edge in the triangle.
   for (int64_t i = 0; i < NumOfElements; i++)
   {
      if (elements[i]->GetType() == Element::TRIANGLE)
      {
         int64_t *v = elements[i]->GetVertices();
         real_t lengths[3] = {};
         for (int e = 0; e < 3; ++e)
         {
            for (int d = 0; d < spaceDim; ++d)
            {
               const real_t delta = vertices[v[e]](d) - vertices[v[(e+1)%3]](d);
               lengths[e] += delta * delta;
            }
         }
         std::rotate(v, v + (std::max_element(lengths, lengths+3) - lengths), v+3);
      }
   }
}

void Mesh::GetEdgeOrdering(const DSTable &v_to_v, Array<int64_t> &order)
{
   const int64_t NumOfEdges = v_to_v.NumberOfEntries();
   order.SetSize(NumOfEdges);
   Array<Pair<real_t, int64_t> > length_idx(NumOfEdges);

   for (int64_t i = 0; i < NumOfVertices; i++)
   {
      for (DSTable::RowIterator it(v_to_v, i); !it; ++it)
      {
         int64_t j = it.Index();
         length_idx[j].one = GetLength(i, it.Column());
         length_idx[j].two = j;
      }
   }

   // Sort by increasing edge-length.
   length_idx.Sort();

   for (int64_t i = 0; i < NumOfEdges; i++)
   {
      order[length_idx[i].two] = i;
   }
}

void Mesh::MarkTetMeshForRefinement(const DSTable &v_to_v)
{
   // Mark the longest tetrahedral edge by rotating the indices so that
   // vertex 0 - vertex 1 is the longest edge in the element.
   Array<int64_t> order;
   GetEdgeOrdering(v_to_v, order);

   for (int64_t i = 0; i < NumOfElements; i++)
   {
      if (elements[i]->GetType() == Element::TETRAHEDRON)
      {
         elements[i]->MarkEdge(v_to_v, order);
      }
   }
   for (int64_t i = 0; i < NumOfBdrElements; i++)
   {
      if (boundary[i]->GetType() == Element::TRIANGLE)
      {
         boundary[i]->MarkEdge(v_to_v, order);
      }
   }
}

void Mesh::Make3D(int64_t nx, int64_t ny, int64_t nz, Element::Type type,
                  real_t sx, real_t sy, real_t sz, bool sfc_ordering)
{
   int64_t x, y, z;

   int64_t NVert, NElem, NBdrElem;

   NVert = (nx+1) * (ny+1) * (nz+1);
   NElem = nx * ny * nz;
   NBdrElem = 2*(nx*ny+nx*nz+ny*nz);
   if (type == Element::TETRAHEDRON)
   {
      NElem *= 6;
      NBdrElem *= 2;
   }
   else if (type == Element::WEDGE)
   {
      NElem *= 2;
      NBdrElem += 2*nx*ny;
   }
   else if (type == Element::PYRAMID)
   {
      NElem *= 6;
      NVert += nx * ny * nz;
   }

   Dim = spaceDim = 3;
   vertices.Reserve(NVert);
   elements.Reserve(NElem);
   boundary.Reserve(NBdrElem);

   real_t coord[3];
   int64_t ind[9];

   // Sets vertices and the corresponding coordinates
   for (z = 0; z <= nz; z++)
   {
      coord[2] = ((real_t) z / nz) * sz;
      for (y = 0; y <= ny; y++)
      {
         coord[1] = ((real_t) y / ny) * sy;
         for (x = 0; x <= nx; x++)
         {
            coord[0] = ((real_t) x / nx) * sx;
            AddVertex(coord);
         }
      }
   }
   if (type == Element::PYRAMID)
   {
      for (z = 0; z < nz; z++)
      {
         coord[2] = (((real_t) z + 0.5) / nz) * sz;
         for (y = 0; y < ny; y++)
         {
            coord[1] = (((real_t) y + 0.5) / ny) * sy;
            for (x = 0; x < nx; x++)
            {
               coord[0] = (((real_t) x + 0.5) / nx) * sx;
               AddVertex(coord);
            }
         }
      }
   }

#define VTX(XC, YC, ZC) ((XC)+((YC)+(ZC)*(ny+1))*(nx+1))
#define VTXP(XC, YC, ZC) ((nx+1)*(ny+1)*(nz+1)+(XC)+((YC)+(ZC)*ny)*nx)

   // Sets elements and the corresponding indices of vertices
   if (sfc_ordering && type == Element::HEXAHEDRON)
   {
      Array<int64_t> sfc;
      GridSfcOrdering3D(nx, ny, nz, sfc);
      MFEM_VERIFY(sfc.Size() == 3*nx*ny*nz, "");

      for (int64_t k = 0; k < nx*ny*nz; k++)
      {
         x = sfc[3*k + 0];
         y = sfc[3*k + 1];
         z = sfc[3*k + 2];

         // *INDENT-OFF*
         ind[0] = VTX(x  , y  , z  );
         ind[1] = VTX(x+1, y  , z  );
         ind[2] = VTX(x+1, y+1, z  );
         ind[3] = VTX(x  , y+1, z  );
         ind[4] = VTX(x  , y  , z+1);
         ind[5] = VTX(x+1, y  , z+1);
         ind[6] = VTX(x+1, y+1, z+1);
         ind[7] = VTX(x  , y+1, z+1);
         // *INDENT-ON*

         AddHex(ind, 1);
      }
   }
   else
   {
      for (z = 0; z < nz; z++)
      {
         for (y = 0; y < ny; y++)
         {
            for (x = 0; x < nx; x++)
            {
               // *INDENT-OFF*
               ind[0] = VTX(x  , y  , z  );
               ind[1] = VTX(x+1, y  , z  );
               ind[2] = VTX(x+1, y+1, z  );
               ind[3] = VTX(x  , y+1, z  );
               ind[4] = VTX(x  , y  , z+1);
               ind[5] = VTX(x+1, y  , z+1);
               ind[6] = VTX(x+1, y+1, z+1);
               ind[7] = VTX(  x, y+1, z+1);
               // *INDENT-ON*
               if (type == Element::TETRAHEDRON)
               {
                  AddHexAsTets(ind, 1);
               }
               else if (type == Element::WEDGE)
               {
                  AddHexAsWedges(ind, 1);
               }
               else if (type == Element::PYRAMID)
               {
                  ind[8] = VTXP(x, y, z);
                  AddHexAsPyramids(ind, 1);
               }
               else
               {
                  AddHex(ind, 1);
               }
            }
         }
      }
   }

   // Sets boundary elements and the corresponding indices of vertices
   // bottom, bdr. attribute 1
   for (y = 0; y < ny; y++)
   {
      for (x = 0; x < nx; x++)
      {
         // *INDENT-OFF*
         ind[0] = VTX(x  , y  , 0);
         ind[1] = VTX(x  , y+1, 0);
         ind[2] = VTX(x+1, y+1, 0);
         ind[3] = VTX(x+1, y  , 0);
         // *INDENT-ON*
         if (type == Element::TETRAHEDRON)
         {
            AddBdrQuadAsTriangles(ind, 1);
         }
         else if (type == Element::WEDGE)
         {
            AddBdrQuadAsTriangles(ind, 1);
         }
         else
         {
            AddBdrQuad(ind, 1);
         }
      }
   }
   // top, bdr. attribute 6
   for (y = 0; y < ny; y++)
   {
      for (x = 0; x < nx; x++)
      {
         // *INDENT-OFF*
         ind[0] = VTX(x  , y  , nz);
         ind[1] = VTX(x+1, y  , nz);
         ind[2] = VTX(x+1, y+1, nz);
         ind[3] = VTX(x  , y+1, nz);
         // *INDENT-ON*
         if (type == Element::TETRAHEDRON)
         {
            AddBdrQuadAsTriangles(ind, 6);
         }
         else if (type == Element::WEDGE)
         {
            AddBdrQuadAsTriangles(ind, 6);
         }
         else
         {
            AddBdrQuad(ind, 6);
         }
      }
   }
   // left, bdr. attribute 5
   for (z = 0; z < nz; z++)
   {
      for (y = 0; y < ny; y++)
      {
         // *INDENT-OFF*
         ind[0] = VTX(0  , y  , z  );
         ind[1] = VTX(0  , y  , z+1);
         ind[2] = VTX(0  , y+1, z+1);
         ind[3] = VTX(0  , y+1, z  );
         // *INDENT-ON*
         if (type == Element::TETRAHEDRON)
         {
            AddBdrQuadAsTriangles(ind, 5);
         }
         else
         {
            AddBdrQuad(ind, 5);
         }
      }
   }
   // right, bdr. attribute 3
   for (z = 0; z < nz; z++)
   {
      for (y = 0; y < ny; y++)
      {
         // *INDENT-OFF*
         ind[0] = VTX(nx, y  , z  );
         ind[1] = VTX(nx, y+1, z  );
         ind[2] = VTX(nx, y+1, z+1);
         ind[3] = VTX(nx, y  , z+1);
         // *INDENT-ON*
         if (type == Element::TETRAHEDRON)
         {
            AddBdrQuadAsTriangles(ind, 3);
         }
         else
         {
            AddBdrQuad(ind, 3);
         }
      }
   }
   // front, bdr. attribute 2
   for (x = 0; x < nx; x++)
   {
      for (z = 0; z < nz; z++)
      {
         // *INDENT-OFF*
         ind[0] = VTX(x  , 0, z  );
         ind[1] = VTX(x+1, 0, z  );
         ind[2] = VTX(x+1, 0, z+1);
         ind[3] = VTX(x  , 0, z+1);
         // *INDENT-ON*
         if (type == Element::TETRAHEDRON)
         {
            AddBdrQuadAsTriangles(ind, 2);
         }
         else
         {
            AddBdrQuad(ind, 2);
         }
      }
   }
   // back, bdr. attribute 4
   for (x = 0; x < nx; x++)
   {
      for (z = 0; z < nz; z++)
      {
         // *INDENT-OFF*
         ind[0] = VTX(x  , ny, z  );
         ind[1] = VTX(x  , ny, z+1);
         ind[2] = VTX(x+1, ny, z+1);
         ind[3] = VTX(x+1, ny, z  );
         // *INDENT-ON*
         if (type == Element::TETRAHEDRON)
         {
            AddBdrQuadAsTriangles(ind, 4);
         }
         else
         {
            AddBdrQuad(ind, 4);
         }
      }
   }

#undef VTX





}

void Mesh::Make2D(int64_t nx, int64_t ny, Element::Type type,
                  real_t sx, real_t sy,
                  bool sfc_ordering)
{
   int64_t i, j, k;


   Dim = spaceDim = 2;

   // Creates quadrilateral mesh
   if (type == Element::QUADRILATERAL)
   {
      NumOfVertices = (nx+1) * (ny+1);
      NumOfElements = nx * ny;
      NumOfBdrElements = 2 * nx + 2 * ny;

      vertices.SetSize(NumOfVertices);
      elements.SetSize(NumOfElements);
      boundary.SetSize(NumOfBdrElements);

      real_t cx, cy;
      int64_t ind[4];

      // Sets vertices and the corresponding coordinates
      k = 0;
      for (j = 0; j < ny+1; j++)
      {
         cy = ((real_t) j / ny) * sy;
         for (i = 0; i < nx+1; i++)
         {
            cx = ((real_t) i / nx) * sx;
            vertices[k](0) = cx;
            vertices[k](1) = cy;
            k++;
         }
      }

      // Sets elements and the corresponding indices of vertices
      if (sfc_ordering)
      {
         Array<int64_t> sfc;
         GridSfcOrdering2D(nx, ny, sfc);
         MFEM_VERIFY(sfc.Size() == 2*nx*ny, "");

         for (k = 0; k < nx*ny; k++)
         {
            i = sfc[2*k + 0];
            j = sfc[2*k + 1];
            ind[0] = i + j*(nx+1);
            ind[1] = i + 1 +j*(nx+1);
            ind[2] = i + 1 + (j+1)*(nx+1);
            ind[3] = i + (j+1)*(nx+1);
            elements[k] = new Quadrilateral(ind);
         }
      }
      else
      {
         k = 0;
         for (j = 0; j < ny; j++)
         {
            for (i = 0; i < nx; i++)
            {
               ind[0] = i + j*(nx+1);
               ind[1] = i + 1 +j*(nx+1);
               ind[2] = i + 1 + (j+1)*(nx+1);
               ind[3] = i + (j+1)*(nx+1);
               elements[k] = new Quadrilateral(ind);
               k++;
            }
         }
      }

      // Sets boundary elements and the corresponding indices of vertices
      int64_t m = (nx+1)*ny;
      for (i = 0; i < nx; i++)
      {
         boundary[i] = new Segment(i, i+1, 1);
         boundary[nx+i] = new Segment(m+i+1, m+i, 3);
      }
      m = nx+1;
      for (j = 0; j < ny; j++)
      {
         boundary[2*nx+j] = new Segment((j+1)*m, j*m, 4);
         boundary[2*nx+ny+j] = new Segment(j*m+nx, (j+1)*m+nx, 2);
      }
   }
   // Creates triangular mesh
   else if (type == Element::TRIANGLE)
   {
      NumOfVertices = (nx+1) * (ny+1);
      NumOfElements = 2 * nx * ny;
      NumOfBdrElements = 2 * nx + 2 * ny;

      vertices.SetSize(NumOfVertices);
      elements.SetSize(NumOfElements);
      boundary.SetSize(NumOfBdrElements);

      real_t cx, cy;
      int64_t ind[3];

      // Sets vertices and the corresponding coordinates
      k = 0;
      for (j = 0; j < ny+1; j++)
      {
         cy = ((real_t) j / ny) * sy;
         for (i = 0; i < nx+1; i++)
         {
            cx = ((real_t) i / nx) * sx;
            vertices[k](0) = cx;
            vertices[k](1) = cy;
            k++;
         }
      }

      // Sets the elements and the corresponding indices of vertices
      k = 0;
      for (j = 0; j < ny; j++)
      {
         for (i = 0; i < nx; i++)
         {
            ind[0] = i + j*(nx+1);
            ind[1] = i + 1 + (j+1)*(nx+1);
            ind[2] = i + (j+1)*(nx+1);
            elements[k] = new Triangle(ind);
            k++;
            ind[1] = i + 1 + j*(nx+1);
            ind[2] = i + 1 + (j+1)*(nx+1);
            elements[k] = new Triangle(ind);
            k++;
         }
      }

      // Sets boundary elements and the corresponding indices of vertices
      int64_t m = (nx+1)*ny;
      for (i = 0; i < nx; i++)
      {
         boundary[i] = new Segment(i, i+1, 1);
         boundary[nx+i] = new Segment(m+i+1, m+i, 3);
      }
      m = nx+1;
      for (j = 0; j < ny; j++)
      {
         boundary[2*nx+j] = new Segment((j+1)*m, j*m, 4);
         boundary[2*nx+ny+j] = new Segment(j*m+nx, (j+1)*m+nx, 2);
      }

      // MarkTriMeshForRefinement(); // done in Finalize(...)
   }
   else
   {
      MFEM_ABORT("Unsupported element type.");
   }

}

void Mesh::Make1D(int64_t n, real_t sx)
{
   int64_t j, ind[1];


   Dim = 1;
   spaceDim = 1;

   NumOfVertices = n + 1;
   NumOfElements = n;
   NumOfBdrElements = 2;
   vertices.SetSize(NumOfVertices);
   elements.SetSize(NumOfElements);
   boundary.SetSize(NumOfBdrElements);

   // Sets vertices and the corresponding coordinates
   for (j = 0; j < n+1; j++)
   {
      vertices[j](0) = ((real_t) j / n) * sx;
   }

   // Sets elements and the corresponding indices of vertices
   for (j = 0; j < n; j++)
   {
      elements[j] = new Segment(j, j+1, 1);
   }

   // Sets the boundary elements
   ind[0] = 0;
   boundary[0] = new Point(ind, 1);
   ind[0] = n;
   boundary[1] = new Point(ind, 2);


}

Element *Mesh::NewElement(int64_t geom)
{
   switch (geom)
   {
      case Geometry::POINT:     return (new Point);
      case Geometry::SEGMENT:   return (new Segment);
      case Geometry::TRIANGLE:  return (new Triangle);
      case Geometry::SQUARE:    return (new Quadrilateral);
      case Geometry::TETRAHEDRON: return (new Tetrahedron);
      case Geometry::CUBE:      return (new Hexahedron);
      case Geometry::PRISM:     return (new Wedge);
      case Geometry::PYRAMID:   return (new Pyramid);
      default:
         MFEM_ABORT("invalid Geometry::Type, geom = " << geom);
   }

   return NULL;
}

bool Mesh::CompactUnusedVertices()
{
   Array<int64_t> v2v(GetNV());
   v2v = -1;
   for (int64_t i = 0; i < GetNE(); i++)
   {
      Element *el = GetElement(i);
      int64_t nv = el->GetNVertices();
      int64_t *v = el->GetVertices();
      for (int64_t j = 0; j < nv; j++)
      {
         v2v[v[j]] = 0;
      }
   }
   for (int64_t i = 0; i < GetNBE(); i++)
   {
      Element *el = GetBdrElement(i);
      int64_t *v = el->GetVertices();
      int64_t nv = el->GetNVertices();
      for (int64_t j = 0; j < nv; j++)
      {
         v2v[v[j]] = 0;
      }
   }
   int64_t num_vert = 0;
   for (int64_t i = 0; i < v2v.Size(); i++)
   {
      if (v2v[i] == 0)
      {
         vertices[num_vert] = vertices[i];
         v2v[i] = num_vert++;
      }
   }

   if (num_vert == v2v.Size()) { return false; }

   vertices.SetSize(num_vert);
   NumOfVertices = num_vert;
   for (int64_t i = 0; i < GetNE(); i++)
   {
      Element *el = GetElement(i);
      int64_t *v = el->GetVertices();
      int64_t nv = el->GetNVertices();
      for (int64_t j = 0; j < nv; j++)
      {
         v[j] = v2v[v[j]];
      }
   }
   for (int64_t i = 0; i < GetNBE(); i++)
   {
      Element *el = GetBdrElement(i);
      int64_t *v = el->GetVertices();
      int64_t nv = el->GetNVertices();
      for (int64_t j = 0; j < nv; j++)
      {
         v[j] = v2v[v[j]];
      }
   }
   return true;
}

void Mesh::GetBoundingBox(std::array<real_t,3> &min, std::array<real_t,3> &max) const
{

   for (int d = 0; d < spaceDim; d++)
   {
      min[d] = std::numeric_limits<real_t>::infinity();
      max[d] = -std::numeric_limits<real_t>::infinity();
   }

   for (int64_t i = 0; i < NumOfVertices; i++)
   {
      const real_t *coord = GetVertex(i);
      for (int d = 0; d < spaceDim; d++)
      {
         if (coord[d] < min[d]) { min[d] = coord[d]; }
         if (coord[d] > max[d]) { max[d] = coord[d]; }
      }
   }
}


Mesh::Mesh(const std::string &filename) : Mesh(0)
{
   named_ifgzstream input(filename);
   MFEM_VERIFY(input, "Could not open " << filename);
   Load(input);
   MFEM_VERIFY(Dim >= 1 && Dim <= 3 && elements.Size() == NumOfElements &&
               boundary.Size() == NumOfBdrElements && vertices.Size() == NumOfVertices,
               "Invalid mesh dimensions or counts.");
   if (!spaceDim) { spaceDim = Dim; }
   MFEM_VERIFY(spaceDim >= Dim && spaceDim <= 3, "Invalid space dimension");
   for (const Element *el : elements)
   {
      if (el->GetType() == Element::TRIANGLE || el->GetType() == Element::TETRAHEDRON)
      { has_simplices = true; break; }
   }
   if (!generate_boundary_before_marking) { MarkForRefinement(); }
}

void Mesh::Load(std::istream &input)
{
   std::string mesh_type;
   getline(input >> std::ws, mesh_type);
   filter_dos(mesh_type);
   int64_t curved = 0;
   if (mesh_type == "MFEM mesh v1.0" || mesh_type == "MFEM mesh v1.2" ||
       mesh_type == "MFEM mesh v1.3")
   {
      const int version = 10 + mesh_type.back() - '0';
      ReadMFEMMesh(input, version, curved);
      if (version >= 12)
      {
         std::string line;
         do
         {
            skip_comment_lines(input, '#');
            MFEM_VERIFY(getline(input, line), "Missing mfem_mesh_end");
            filter_dos(line);
         } while (line != "mfem_mesh_end");
      }
   }
   else if (mesh_type == "MFEM INLINE mesh v1.0") { ReadInlineMesh(input); }
   else if (mesh_type == "$MeshFormat") { ReadGmshMesh(input); generate_boundary_before_marking = !GetNBE(); }
   else if (mesh_type.rfind("# vtk DataFile Version", 0) == 0)
   {
      ReadVTKMesh(input);
      generate_boundary_before_marking = !GetNBE();
   }
   else if (mesh_type.rfind("<VTKFile ", 0) == 0 || mesh_type.rfind("<?xml", 0) == 0)
   {
      ReadXML_VTKMesh(input, mesh_type);
      generate_boundary_before_marking = !GetNBE();
   }
   else if (mesh_type == "linemesh") { ReadLineMesh(input); }
   else if (mesh_type == "areamesh2") { ReadNetgen2DMesh(input, curved); }
   else if (mesh_type == "NETGEN" || mesh_type == "NETGEN_Neutral_Format") { ReadNetgen3DMesh(input); }
   else if (mesh_type == "TrueGrid") { ReadTrueGridMesh(input); }
   else { MFEM_ABORT("Unsupported mesh format: " << mesh_type); }
   MFEM_VERIFY(!curved, "The partition writer requires vertex coordinates for a straight-sided mesh.");
}

int64_t Mesh::FindComponents(Array<int64_t> &component) const
{
   const Table &elem_elem = *cell_neighbors;
   const int64_t num_elem = elem_elem.Size();
   const int64_t *i_elem_elem = elem_elem.GetI();
   const int64_t *j_elem_elem = elem_elem.GetJ();

   component.SetSize(num_elem);
   component = -1;

   Array<int64_t> elem_stack(num_elem);

   int64_t num_comp = 0;

   int64_t stack_p = 0;
   int64_t stack_top_p = 0; // points to the first unused element in the stack
   for (int64_t elem = 0; elem < num_elem; elem++)
   {
      if (component[elem] >= 0) { continue; }

      component[elem] = num_comp;
      ++num_comp;

      elem_stack[stack_top_p++] = elem;

      for ( ; stack_p < stack_top_p; stack_p++)
      {
         const int64_t i = elem_stack[stack_p];
         for (int64_t j = i_elem_elem[i]; j < i_elem_elem[i+1]; j++)
         {
            const int64_t k = j_elem_elem[j];
            if (component[k] < 0)
            {
               component[k] = component[i];
               elem_stack[stack_top_p++] = k;
            }
            else if (component[k] != component[i])
            {
               MFEM_ABORT("");
            }
         }
      }
   }
   return num_comp;
}

Array<int64_t> Mesh::GeneratePartitioning(int64_t nparts, int workers,
                                          GraphPartitioner backend)
{
   MFEM_VERIFY(cell_neighbors && nparts > 0, "BuildGraph requires a positive partition count");
   Array<int64_t> partitioning(NumOfElements);
   if (nparts == 1) { partitioning = 0; }
   else if (NumOfElements <= nparts)
   {
      for (int64_t i = 0; i < NumOfElements; ++i) { partitioning[i] = i; }
   }
   else if (backend)
   {
      const auto cut = backend(*cell_neighbors, nparts, workers, partitioning);
      mfem::out << "Mesh::GeneratePartitioning(...): edgecut = " << cut << std::endl;
   }
   else
   {
      static_assert(std::is_same<idx_t, int64_t>::value, "Build METIS 5 with 64-bit indices");
      idx_t options[METIS_NOPTIONS];
      METIS_SetDefaultOptions(options);
      {
         Array<int64_t> components;
         options[METIS_OPTION_CONTIG] = FindComponents(components) == 1;
      }
      idx_t n = NumOfElements, ncon = 1, edgecut = 0;
      int status = METIS_PartGraphKway(&n, &ncon, cell_neighbors->GetI(), cell_neighbors->GetJ(),
                                       nullptr, nullptr, nullptr, &nparts, nullptr, nullptr,
                                       options, &edgecut, partitioning.GetData());
      MFEM_VERIFY(status == METIS_OK, "METIS_PartGraphKway failed: " << status);
      mfem::out << "Mesh::GeneratePartitioning(...): edgecut = " << edgecut << std::endl;
   }
   cell_neighbors.reset();
   // Check for empty partitionings (a "feature" in METIS)
   if (nparts > 1 && NumOfElements > nparts)
   {
      Array< Pair<int64_t,int64_t> > psize(nparts);
      int64_t i, empty_parts;

      // Count how many elements are in each partition, and store the result in
      // psize, where psize[i].one is the number of elements, and psize[i].two
      // is partition index. Keep track of the number of empty parts.
      auto count_partition_elements = [&]()
      {
         for (i = 0; i < nparts; i++)
         {
            psize[i].one = 0;
            psize[i].two = i;
         }

         for (i = 0; i < NumOfElements; i++)
         {
            psize[partitioning[i]].one++;
         }

         empty_parts = 0;
         for (i = 0; i < nparts; i++)
         {
            if (psize[i].one == 0) { empty_parts++; }
         }
      };

      count_partition_elements();

      // This code just split the largest partitionings in two.
      // Do we need to replace it with something better?
      while (empty_parts)
      {
         {
            mfem::err << "Mesh::GeneratePartitioning(...): partitioner returned "
                      << empty_parts << " empty parts!"
                      << " Applying a simple fix ..." << endl;
         }

         SortPairs<int64_t,int64_t>(psize, nparts);

         for (i = nparts-1; i > nparts-1-empty_parts; i--)
         {
            psize[i].one /= 2;
         }

         for (int64_t j = 0; j < NumOfElements; j++)
         {
            for (i = nparts-1; i > nparts-1-empty_parts; i--)
            {
               if (psize[i].one == 0 || partitioning[j] != psize[i].two)
               {
                  continue;
               }
               else
               {
                  partitioning[j] = psize[nparts-1-i].two;
                  psize[i].one--;
               }
            }
         }

         // Check for empty partitionings again
         count_partition_elements();
      }
   }

   return partitioning;

}

} // namespace mfem
