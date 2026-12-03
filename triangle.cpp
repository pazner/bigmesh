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

#include "triangle.hpp"

namespace mfem
{

Triangle::Triangle(const int64_t *ind,
                   int64_t attr) : Element(Geometry::TRIANGLE)
{
   attribute = attr;
   for (int64_t i = 0; i < 3; i++)
   {
      indices[i] = ind[i];
   }
}

Triangle::Triangle(int64_t ind1, int64_t ind2, int64_t ind3, int64_t attr)
   : Element(Geometry::TRIANGLE)
{
   attribute  = attr;
   indices[0] = ind1;
   indices[1] = ind2;
   indices[2] = ind3;
}

void Triangle::SetVertices(const int64_t *ind)
{
   for (int64_t i = 0; i < 3; i++)
   {
      indices[i] = ind[i];
   }
}

// Static method
void Triangle::MarkEdge(int64_t *indices, const DSTable &v_to_v,
                        const int64_t *length)
{
   int64_t l, L, j, ind[3], i;

   L = length[ v_to_v(indices[0], indices[1]) ]; j = 0;
   if ( (l = length[ v_to_v(indices[1], indices[2]) ]) > L ) { L = l; j = 1; }
   if ( (l = length[ v_to_v(indices[2], indices[0]) ]) > L ) { j = 2; }

   for (i = 0; i < 3; i++)
   {
      ind[i] = indices[i];
   }

   switch (j)
   {
      case 1:
         indices[0] = ind[1]; indices[1] = ind[2]; indices[2] = ind[0];
         break;
      case 2:
         indices[0] = ind[2]; indices[1] = ind[0]; indices[2] = ind[1];
         break;
   }
}

void Triangle::GetVertices(Array<int64_t> &v) const
{
   v.SetSize(3);
   std::copy(indices, indices + 3, v.begin());
}

void Triangle::SetVertices(const Array<int64_t> &v)
{
   MFEM_ASSERT(v.Size() == 3, "!");
   std::copy(v.begin(), v.end(), indices);
}

} // namespace mfem
