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

#ifndef MFEM_ELEMENT
#define MFEM_ELEMENT

#include "array.hpp"
#include "table.hpp"
#include "geom.hpp"

namespace mfem
{

class Mesh;

/// Abstract data type element
class Element
{
protected:

   /// Element's attribute (specifying material property, etc).
   int64_t attribute;

   /// Element's type from the Finite Element's perspective
   Geometry::Type base_geom;

public:

   /// Constants for the classes derived from Element.
   enum Type { POINT, SEGMENT, TRIANGLE, QUADRILATERAL,
               TETRAHEDRON, HEXAHEDRON, WEDGE, PYRAMID
             };

   /// Default element constructor.
   explicit Element(Geometry::Type bg = Geometry::POINT)
   { attribute = 1; base_geom = bg; }

   /// Returns element's type
   virtual Type GetType() const = 0;

   Geometry::Type GetGeometryType() const { return base_geom; }

   /// Return element's attribute.
   inline int64_t GetAttribute() const { return attribute; }

   /// Set element's attribute.
   inline void SetAttribute(const int64_t attr) { attribute = attr; }

   /// Get the indices defining the vertices.
   virtual void GetVertices(Array<int64_t> &v) const;

   /// Set the indices defining the vertices.
   virtual void SetVertices(const Array<int64_t> &v);

   /// Set the indices defining the vertices.
   virtual void SetVertices(const int64_t *ind);

   /// @note The returned array should NOT be deleted by the caller.
   virtual int64_t *GetVertices() = 0;

   const int64_t *GetVertices() const
   { return const_cast<Element *>(this)->GetVertices(); }

   virtual int64_t GetNVertices() const = 0;

   virtual int64_t GetNEdges() const = 0;

   virtual const int64_t *GetEdgeVertices(int64_t) const = 0;

   virtual int64_t GetNFaces() const = 0;

   virtual int64_t GetNFaceVertices(int64_t fi) const = 0;

   virtual const int64_t *GetFaceVertices(int64_t fi) const = 0;

   /// Mark the longest edge by assuming/changing the order of the vertices.
   virtual void MarkEdge(const DSTable &v_to_v, const int64_t *length) {}

   /// @note The returned object should be deleted by the caller.
   virtual Element *Duplicate(Mesh *m) const = 0;

   /// Destroys element.
   virtual ~Element() { }
};

/// Data type point element
class Point : public Element
{
protected:
   int64_t indices[1];

public:
   typedef Geometry::Constants<Geometry::POINT> geom_t;

   Point() : Element(Geometry::POINT) {}

   /// Constructs point by specifying the indices and the attribute.
   Point(const int64_t *ind, int64_t attr = 1);

   /// Return element's type.
   Type GetType() const override { return Element::POINT; }

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t *GetVertices() override { return indices; }

   int64_t GetNVertices() const override { return 1; }

   int64_t GetNEdges() const override { return (0); }

   const int64_t *GetEdgeVertices(int64_t ei) const override { return NULL; }

   int64_t GetNFaces() const override { return 0; }

   int64_t GetNFaceVertices(int64_t) const override { return 0; }

   const int64_t *GetFaceVertices(int64_t fi) const override { return NULL; }

   Element *Duplicate(Mesh *m) const override
   { return new Point(indices, attribute); }

   virtual ~Point() = default;
};

/// Data type line segment element
class Segment : public Element
{
protected:
   int64_t indices[2];

public:
   typedef Geometry::Constants<Geometry::SEGMENT> geom_t;

   Segment() : Element(Geometry::SEGMENT) {}

   /// Constructs triangle by specifying the indices and the attribute.
   Segment(const int64_t *ind, int64_t attr = 1);

   /// Constructs triangle by specifying the indices and the attribute.
   Segment(int64_t ind1, int64_t ind2, int64_t attr = 1);

   /// Return element's type.
   Type GetType() const override { return Element::SEGMENT; }

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t * GetVertices () override { return indices; }

   int64_t GetNVertices() const override { return 2; }

   int64_t GetNEdges() const override { return 0; }

   const int64_t *GetEdgeVertices(int64_t ei) const override { return NULL; }

   int64_t GetNFaces() const override { return 0; }

   int64_t GetNFaceVertices(int64_t) const override { return 0; }

   const int64_t *GetFaceVertices(int64_t fi) const override { return NULL; }

   Element *Duplicate(Mesh *m) const override
   { return new Segment(indices, attribute); }

   virtual ~Segment() = default;
};

/// Data type triangle element
class Triangle : public Element
{
protected:
   int64_t indices[3];

public:
   typedef Geometry::Constants<Geometry::TRIANGLE> geom_t;

   Triangle() : Element(Geometry::TRIANGLE) { }

   /// Constructs triangle by specifying the indices and the attribute.
   Triangle(const int64_t *ind, int64_t attr = 1);

   /// Constructs triangle by specifying the indices and the attribute.
   Triangle(int64_t ind1, int64_t ind2, int64_t ind3, int64_t attr = 1);

   /// Return element's type.
   Type GetType() const override { return Element::TRIANGLE; }

   static void MarkEdge(int64_t *indices, const DSTable &v_to_v,
                        const int64_t *length);

   /// Mark the longest edge by assuming/changing the order of the vertices.
   void MarkEdge(const DSTable &v_to_v, const int64_t *length) override
   { MarkEdge(indices, v_to_v, length); }

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t * GetVertices () override { return indices; }

   int64_t GetNVertices() const override { return 3; }

   int64_t GetNEdges() const override { return (3); }

   const int64_t *GetEdgeVertices(int64_t ei) const override
   { return geom_t::Edges[ei]; }

   int64_t GetNFaces() const override { return 0; }

   int64_t GetNFaceVertices(int64_t) const override { return 0; }

   const int64_t *GetFaceVertices(int64_t fi) const override
   { MFEM_ABORT("not implemented"); return NULL; }

   Element *Duplicate(Mesh *m) const override
   { return new Triangle(indices, attribute); }

   virtual ~Triangle() = default;
};

/// Data type quadrilateral element
class Quadrilateral : public Element
{
protected:
   int64_t indices[4];

public:
   typedef Geometry::Constants<Geometry::SQUARE> geom_t;

   Quadrilateral() : Element(Geometry::SQUARE) {}

   /// Constructs quadrilateral by specifying the indices and the attribute.
   Quadrilateral(const int64_t *ind, int64_t attr = 1);

   /// Constructs quadrilateral by specifying the indices and the attribute.
   Quadrilateral(int64_t ind1, int64_t ind2, int64_t ind3, int64_t ind4,
                 int64_t attr = 1);

   /// Return element's type
   Type GetType() const override { return Element::QUADRILATERAL; }

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t * GetVertices () override { return indices; }

   int64_t GetNVertices() const override { return 4; }

   int64_t GetNEdges() const override { return (4); }

   const int64_t *GetEdgeVertices(int64_t ei) const override
   { return geom_t::Edges[ei]; }

   int64_t GetNFaces() const override { return 0; }

   int64_t GetNFaceVertices(int64_t) const override { return 0; }

   const int64_t *GetFaceVertices(int64_t fi) const override { return NULL; }

   Element *Duplicate(Mesh *m) const override
   { return new Quadrilateral(indices, attribute); }

   virtual ~Quadrilateral() = default;
};

/// Data type tetrahedron element
class Tetrahedron : public Element
{
protected:
   int64_t indices[4];

   /** The refinement flag keeps (in order) :
       1. Two marked edges given with local index (0..5) for the two faces
       that don't have the refinement edge as edge. The refinement edge
       is determined by the first two nodes of the tetrahedron. Each
       marked edge is stored in 3 bits (or as implemented in the functions
       CreateRefinementFlag and ParseRefinementFlag.
       2. Type of the element, stored in the next 3 bits.
       3. The rest is free for now. **/
   int64_t refinement_flag;

public:
   typedef Geometry::Constants<Geometry::TETRAHEDRON> geom_t;

   /// Constants for different types of tetrahedrons.
   enum { TYPE_PU=0, TYPE_A=1, TYPE_PF=2, TYPE_O=3, TYPE_M=4 };

   Tetrahedron() : Element(Geometry::TETRAHEDRON)
   { refinement_flag = 0; }

   /// Constructs tetrahedron by specifying the indices and the attribute.
   Tetrahedron(const int64_t *ind, int64_t attr = 1);

   /// Constructs tetrahedron by specifying the indices and the attribute.
   Tetrahedron(int64_t ind1, int64_t ind2, int64_t ind3, int64_t ind4,
               int64_t attr = 1);

   /// Initialize the vertex indices and the attribute of a Tetrahedron.
   void Init(int64_t ind1, int64_t ind2, int64_t ind3, int64_t ind4,
             int64_t attr = 1,
             int64_t ref_flag = 0);

   /// Return element's type.
   Type GetType() const override { return Element::TETRAHEDRON; }

   void  ParseRefinementFlag(int64_t refinement_edges[2], int64_t &type,
                             int64_t &flag) const;
   void CreateRefinementFlag(int64_t refinement_edges[2], int64_t  type,
                             int64_t  flag = 0);

   void GetMarkedFace(const int64_t face, int64_t *fv) const;

   int64_t GetRefinementFlag() const { return refinement_flag; }

   void SetRefinementFlag(int64_t rf) { refinement_flag = rf; }

   /** Reorder the vertices so that the longest edge is from vertex 0
       to vertex 1. If called it should be once from the mesh constructor,
       because the order may be used later for setting the edges. **/
   void MarkEdge(const DSTable &v_to_v, const int64_t *length) override;

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t * GetVertices () override { return indices; }

   int64_t GetNVertices() const override { return 4; }

   int64_t GetNEdges() const override { return (6); }

   const int64_t *GetEdgeVertices(int64_t ei) const override
   { return geom_t::Edges[ei]; }

   int64_t GetNFaces() const override { return 4; }

   int64_t GetNFaceVertices(int64_t) const override { return 3; }

   const int64_t *GetFaceVertices(int64_t fi) const override
   { return geom_t::FaceVert[fi]; }

   Element *Duplicate(Mesh *m) const override;

   virtual ~Tetrahedron() = default;
};

/// Data type hexahedron element
class Hexahedron : public Element
{
protected:
   int64_t indices[8];

public:
   typedef Geometry::Constants<Geometry::CUBE> geom_t;

   Hexahedron() : Element(Geometry::CUBE) { }

   /// Constructs hexahedron by specifying the indices and the attribute.
   Hexahedron(const int64_t *ind, int64_t attr = 1);

   /// Constructs hexahedron by specifying the indices and the attribute.
   Hexahedron(int64_t ind1, int64_t ind2, int64_t ind3, int64_t ind4,
              int64_t ind5, int64_t ind6, int64_t ind7, int64_t ind8, int64_t attr = 1);

   /// Return element's type
   Type GetType() const override { return Element::HEXAHEDRON; }

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t * GetVertices () override { return indices; }

   int64_t GetNVertices() const override { return 8; }

   int64_t GetNEdges() const override { return 12; }

   const int64_t *GetEdgeVertices(int64_t ei) const override
   { return geom_t::Edges[ei]; }

   int64_t GetNFaces() const override { return 6; }

   int64_t GetNFaceVertices(int64_t) const override { return 4; }

   const int64_t *GetFaceVertices(int64_t fi) const override
   { return geom_t::FaceVert[fi]; }

   Element *Duplicate(Mesh *m) const override
   { return new Hexahedron(indices, attribute); }

   virtual ~Hexahedron() = default;
};

/// Data type Wedge element
class Wedge : public Element
{
protected:
   int64_t indices[6];

public:
   typedef Geometry::Constants<Geometry::PRISM> geom_t;

   Wedge() : Element(Geometry::PRISM) { }

   /// Constructs wedge by specifying the indices and the attribute.
   Wedge(const int64_t *ind, int64_t attr = 1);

   /// Constructs wedge by specifying the indices and the attribute.
   Wedge(int64_t ind1, int64_t ind2, int64_t ind3, int64_t ind4, int64_t ind5,
         int64_t ind6,
         int64_t attr = 1);

   /// Return element's type.
   Type GetType() const override { return Element::WEDGE; }

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t * GetVertices () override { return indices; }

   int64_t GetNVertices() const override { return 6; }

   int64_t GetNEdges() const override { return 9; }

   const int64_t *GetEdgeVertices(int64_t ei) const override
   { return geom_t::Edges[ei]; }

   int64_t GetNFaces() const override { return 5; }

   int64_t GetNFaceVertices(int64_t fi) const override
   { return (fi < 2) ? 3 : 4; }

   const int64_t *GetFaceVertices(int64_t fi) const override
   { return geom_t::FaceVert[fi]; }

   Element *Duplicate(Mesh *m) const override
   { return new Wedge(indices, attribute); }

   virtual ~Wedge() = default;
};

/// Data type Pyramid element
class Pyramid : public Element
{
protected:
   int64_t indices[5];

public:
   typedef Geometry::Constants<Geometry::PYRAMID> geom_t;

   Pyramid() : Element(Geometry::PYRAMID) { }

   /// Constructs pyramid by specifying the indices and the attribute.
   Pyramid(const int64_t *ind, int64_t attr = 1);

   /// Constructs pyramid by specifying the indices and the attribute.
   Pyramid(int64_t ind1, int64_t ind2, int64_t ind3, int64_t ind4, int64_t ind5,
           int64_t attr = 1);

   /// Return element's type.
   Type GetType() const override { return Element::PYRAMID; }

   using Element::GetVertices;

   /// @note The returned array should NOT be deleted by the caller.
   int64_t * GetVertices () override { return indices; }

   int64_t GetNVertices() const override { return 5; }

   int64_t GetNEdges() const override { return 8; }

   const int64_t *GetEdgeVertices(int64_t ei) const override
   { return geom_t::Edges[ei]; }

   int64_t GetNFaces() const override { return 5; }

   int64_t GetNFaceVertices(int64_t fi) const override
   { return ( ( fi < 1 ) ? 4 : 3); }

   const int64_t *GetFaceVertices(int64_t fi) const override
   { return geom_t::FaceVert[fi]; }

   Element *Duplicate(Mesh *m) const override
   { return new Pyramid(indices, attribute); }

   virtual ~Pyramid() = default;
};

extern class LinearPyramidFiniteElement PyramidFE;

} // namespace mfem

#endif
