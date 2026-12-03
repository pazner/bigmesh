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

#ifndef MFEM_TABLE
#define MFEM_TABLE

// Data types for Table.

#include "array.hpp"
#include "globals.hpp"
#include <ostream>
#include <istream>

namespace mfem
{

// Compressed row storage for cell neighbors and rank-to-cell mappings.
class Table
{
   Array<int64_t> I, J;
public:
   int64_t Size() const { return I.Size()-1; }
   int64_t RowSize(int64_t r) const { return I[r+1]-I[r]; }
   const int64_t *GetRow(int64_t r) const { return J.GetData()+I[r]; }
   int64_t *GetRow(int64_t r) { return J.GetData()+I[r]; }
   int64_t *GetI() { return I.GetData(); }
   int64_t *GetJ() { return J.GetData(); }
   const int64_t *GetI() const { return I.GetData(); }
   const int64_t *GetJ() const { return J.GetData(); }

   void MakeI(int64_t rows) { I.SetSize(rows+1); I = 0; }
   void AddColumnsInRow(int64_t row, int64_t count) { I[row] += count; }
   void MakeJ();
   void CompactRows();
   void GroupByRank(const Array<int64_t> &ranks, int64_t np);
};

class DSTable
{
private:
   class Node
   {
   public:
      Node *Prev;
      int64_t  Column, Index;
   };

   int64_t  NumRows, NumEntries;
   Node **Rows;
   BlockArray<Node> nodes;

   int64_t Push_(int64_t r, int64_t c);
   int64_t Index(int64_t r, int64_t c) const;

public:
   DSTable(int64_t nrows);
   int64_t NumberOfRows() const { return (NumRows); }
   int64_t NumberOfEntries() const { return (NumEntries); }
   int64_t Push(int64_t a, int64_t b)
   { return ((a <= b) ? Push_(a, b) : Push_(b, a)); }
   int64_t operator()(int64_t a, int64_t b) const
   { return ((a <= b) ? Index(a, b) : Index(b, a)); }
   ~DSTable();

   class RowIterator
   {
   private:
      Node *n;
   public:
      RowIterator (const DSTable &t, int64_t r) { n = t.Rows[r]; }
      int64_t operator!() { return (n != NULL); }
      void operator++() { n = n->Prev; }
      int64_t Column() { return (n->Column); }
      int64_t Index() { return (n->Index); }
      void SetIndex(int64_t new_idx) { n->Index = new_idx; }
   };
};

}

#endif
