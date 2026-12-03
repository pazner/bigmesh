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

#ifndef MFEM_VTK
#define MFEM_VTK

#include <cstdint>
#include <string>

#include "array.hpp"
#include "geom.hpp"
#include "binaryio.hpp"

namespace mfem
{

// Helpers for reading and writing VTK format

/// @brief Helper class for converting between MFEM and VTK geometry types.
///
/// Note: The VTK element types defined are at: https://git.io/JvZLm
struct VTKGeometry
{
   /// @name VTK geometry types
   ///@{
   static const int64_t POINT = 1;

   /// @name Low-order (linear, straight-sided) VTK geometric types
   ///@{
   static const int64_t SEGMENT = 3;
   static const int64_t TRIANGLE = 5;
   static const int64_t SQUARE = 9;
   static const int64_t TETRAHEDRON = 10;
   static const int64_t CUBE = 12;
   static const int64_t PRISM = 13;
   static const int64_t PYRAMID = 14;
   ///@}

   /// @name Legacy quadratic VTK geometric types
   ///@{
   static const int64_t QUADRATIC_SEGMENT = 21;
   static const int64_t QUADRATIC_TRIANGLE = 22;
   static const int64_t BIQUADRATIC_SQUARE = 28;
   static const int64_t QUADRATIC_TETRAHEDRON = 24;
   static const int64_t TRIQUADRATIC_CUBE = 29;
   static const int64_t QUADRATIC_PRISM = 26;
   static const int64_t BIQUADRATIC_QUADRATIC_PRISM = 32;
   static const int64_t QUADRATIC_PYRAMID = 27;
   ///@}

   /// @name Arbitrary-order VTK geometric types
   ///@{
   static const int64_t LAGRANGE_SEGMENT = 68;
   static const int64_t LAGRANGE_TRIANGLE = 69;
   static const int64_t LAGRANGE_SQUARE = 70;
   static const int64_t LAGRANGE_TETRAHEDRON = 71;
   static const int64_t LAGRANGE_CUBE = 72;
   static const int64_t LAGRANGE_PRISM = 73;
   static const int64_t LAGRANGE_PYRAMID = 74;
   ///@}
   ///@}

   /// Permutation from MFEM's prism ordering to VTK's prism ordering.
   static const int64_t PrismMap[6];

   /// @brief Permutation from MFEM's vertex ordering to VTK's vertex ordering.
   /// @note If the MFEM and VTK orderings are the same, the vertex permutation
   /// will be NULL.
   static const int64_t *VertexPermutation[Geometry::NUM_GEOMETRIES];

   /// Map from MFEM's Geometry::Type to linear VTK geometries.
   static const int64_t Map[Geometry::NUM_GEOMETRIES];
   /// Map from MFEM's Geometry::Type to legacy quadratic VTK geometries/
   static const int64_t QuadraticMap[Geometry::NUM_GEOMETRIES];
   /// Map from MFEM's Geometry::Type to arbitrary-order Lagrange VTK geometries
   static const int64_t HighOrderMap[Geometry::NUM_GEOMETRIES];

   /// Given a VTK geometry type, return the corresponding MFEM Geometry::Type.
   static Geometry::Type GetMFEMGeometry(int64_t vtk_geom);
   /// @brief Does the given VTK geometry type describe an arbitrary-order
   /// Lagrange element?
   static bool IsLagrange(int64_t vtk_geom);
   /// @brief Does the given VTK geometry type describe a legacy quadratic
   /// element?
   static bool IsQuadratic(int64_t vtk_geom);
   /// @brief For the given VTK geometry type and number of points, return the
   /// order of the element.
   static int64_t GetOrder(int64_t vtk_geom, int64_t npoints);
};

const char *VTKByteOrder();

} // namespace mfem

#endif
