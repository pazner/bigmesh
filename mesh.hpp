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

#ifndef MFEM_MESH
#define MFEM_MESH

#include <map>
#include "element.hpp"
#include "vertex.hpp"

#include <array>
#include <memory>
#include <vector>

namespace mfem
{

class Mesh
{
   friend class MeshPartitioner;
protected:
   int64_t Dim = 0, spaceDim = 0;
   int64_t NumOfVertices = 0, NumOfElements = 0, NumOfBdrElements = 0;
   Array<Vertex> vertices;
   Array<Element*> elements, boundary;
   std::unique_ptr<Table> cell_neighbors;
   Array<int64_t> boundary_owner;
   bool generate_boundary_before_marking = false;
   bool has_simplices = false;

   explicit Mesh(int64_t dim) : Dim(dim), spaceDim(dim) {}
   bool CompactUnusedVertices();
   int64_t FindComponents(Array<int64_t> &component) const;
   void GetBoundingBox(std::array<real_t,3> &min, std::array<real_t,3> &max) const;
   void GetElementCenter(int64_t i, std::array<real_t,3> &center) const
   {
      const Element *el = GetElement(i);
      const int64_t *verts = el->GetVertices();
      center.fill(0.0);
      for (int d = 0; d < spaceDim; ++d)
      {
         for (int iv = 0; iv < el->GetNVertices(); ++iv)
         {
            center[d] += vertices[verts[iv]](d);
         }
         center[d] /= real_t(el->GetNVertices());
      }
   }
   int64_t AddVertex(const real_t *coords);
   int64_t AddQuad(const int64_t *vi, int64_t attr);
   int64_t AddHex(const int64_t *vi, int64_t attr);

private:
   void Load(std::istream &input);
   Element *NewElement(int64_t geom);
   int64_t AddBdrElement(Element *elem);
   int64_t AddBdrPoint(int64_t vertex, int64_t attr = 1);
   int64_t AddBdrTriangle(const int64_t *vi, int64_t attr);
   int64_t AddBdrQuad(const int64_t *vi, int64_t attr);
   void AddBdrQuadAsTriangles(const int64_t *vi, int64_t attr);
   int64_t AddTet(const int64_t *vi, int64_t attr);
   int64_t AddWedge(const int64_t *vi, int64_t attr);
   int64_t AddPyramid(const int64_t *vi, int64_t attr);
   void AddHexAsTets(const int64_t *vi, int64_t attr);
   void AddHexAsWedges(const int64_t *vi, int64_t attr);
   void AddHexAsPyramids(const int64_t *vi, int64_t attr);
   void Make1D(int64_t nx, real_t sx);
   void Make2D(int64_t nx, int64_t ny, Element::Type type, real_t sx, real_t sy,
               bool sfc_ordering);
   void Make3D(int64_t nx, int64_t ny, int64_t nz, Element::Type type,
               real_t sx, real_t sy, real_t sz, bool sfc_ordering);
   void MarkForRefinement();
   void MarkTriMeshForRefinement();
   void MarkTetMeshForRefinement(const DSTable &edges);
   void GetEdgeOrdering(const DSTable &edges, Array<int64_t> &order);
   real_t GetLength(int64_t i, int64_t j) const;
   void ReadMFEMMesh(std::istream &input, int64_t version, int64_t &curved);
   void ReadLineMesh(std::istream &input);
   void ReadNetgen2DMesh(std::istream &input, int64_t &curved);
   void ReadNetgen3DMesh(std::istream &input);
   void ReadTrueGridMesh(std::istream &input);
   void CreateVTKMesh(const Array<real_t> &points, const Array<int64_t> &cell_data,
                      const Array<int64_t> &cell_offsets,
                      const Array<int64_t> &cell_types,
                      const Array<int64_t> &cell_attributes);
   void ReadVTKMesh(std::istream &input);
   void ReadXML_VTKMesh(std::istream &input, const std::string &xml_prefix="");
   void ReadInlineMesh(std::istream &input);
   class GmshReader;
   void ReadGmshMesh(std::istream &input);


public:
   using AttributeSets = std::map<std::string, std::vector<int64_t>>;
   AttributeSets attribute_sets, bdr_attribute_sets;
   explicit Mesh(const std::string &filename);
   Mesh(const Mesh &) = delete;
   Mesh(Mesh &&);
   ~Mesh();

   int64_t Dimension() const { return Dim; }
   int64_t SpaceDimension() const { return spaceDim; }
   int64_t GetNE() const { return NumOfElements; }
   int64_t GetNBE() const { return NumOfBdrElements; }
   int64_t GetNV() const { return NumOfVertices; }
   const Element *GetElement(int64_t i) const { return elements[i]; }
   Element *GetElement(int64_t i) { return elements[i]; }
   const Element *GetBdrElement(int64_t i) const { return boundary[i]; }
   Element *GetBdrElement(int64_t i) { return boundary[i]; }
   const real_t *GetVertex(int64_t i) const { return vertices[i](); }
   void BuildGraph(bool generate_boundary = false, Array<int64_t> *boundary_side = nullptr,
                   int workers = 1);
   using GraphPartitioner = int64_t (*)(Table &, int64_t, int, Array<int64_t> &);
   Array<int64_t> GeneratePartitioning(int64_t nparts, int workers = 1,
                                       GraphPartitioner backend = nullptr);
};

class MeshPartitioner
{
   const Mesh &mesh;
   Table part_to_element, part_to_boundary;
   struct Group
   {
      std::vector<int64_t> ranks;
      // Flat global vertex IDs for points, edges, triangles and quads.
      std::array<std::vector<int64_t>, 4> entities;
   };
   std::vector<Group> groups;
   std::vector<std::vector<int64_t>> rank_groups;


public:
   MeshPartitioner(const Mesh &mesh, int64_t np, const Array<int64_t> &parts);
   void WritePart(int64_t rank, std::ostream &os) const;
};

} // namespace mfem

#endif
