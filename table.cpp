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

// Implementation of data types Table.

#include "array.hpp"
#include "table.hpp"
#include "error.hpp"

#include <iostream>
#include <iomanip>

namespace mfem
{

using namespace std;

void Table::MakeJ()
{
   int64_t offset = 0;
   for (int64_t &entry : I)
   {
      const auto count = entry;
      entry = offset;
      offset += count;
   }
   J.SetSize(offset);
}

// Discard empty neighbor slots after the face matching pass.
void Table::CompactRows()
{
   int64_t dst = 0;
   for (int64_t r = 0; r < Size(); ++r)
   {
      const int64_t start = I[r];
      I[r] = dst;
      for (int64_t i = start; i < I[r+1] && J[i] >= 0; ++i) { J[dst++] = J[i]; }
   }
   I.Last() = dst;
   J.SetSize(dst);
}

void Table::GroupByRank(const Array<int64_t> &ranks, int64_t np)
{
   MakeI(np);
   for (auto rank : ranks) { ++I[rank]; }
   MakeJ();
   Array<int64_t> next(I);
   for (int64_t i = 0; i < ranks.Size(); ++i) { J[next[ranks[i]]++] = i; }
}

DSTable::DSTable(int64_t nrows)
{
   Rows = new Node*[nrows];
   for (int64_t i = 0; i < nrows; i++)
   {
      Rows[i] = NULL;
   }
   NumRows = nrows;
   NumEntries = 0;
}

int64_t DSTable::Push_(int64_t r, int64_t c)
{
   MFEM_ASSERT(r >= 0 && r < NumRows,
               "Row out of bounds: r = " << r << ", NumRows = " << NumRows);
   Node *n;
   for (n = Rows[r]; n != NULL; n = n->Prev)
   {
      if (n->Column == c)
      {
         return (n->Index);
      }
   }
   n = &nodes[nodes.Append()];
   n->Column = c;
   n->Index  = NumEntries;
   n->Prev   = Rows[r];
   Rows[r]   = n;
   return (NumEntries++);
}

int64_t DSTable::Index(int64_t r, int64_t c) const
{
   MFEM_ASSERT( r>=0, "Row index must be non-negative, not "<<r);
   if (r >= NumRows)
   {
      return (-1);
   }
   for (Node *n = Rows[r]; n != NULL; n = n->Prev)
   {
      if (n->Column == c)
      {
         return (n->Index);
      }
   }
   return (-1);
}

DSTable::~DSTable()
{
   delete [] Rows;
}

}
