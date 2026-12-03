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

#ifndef MFEM_ARRAY
#define MFEM_ARRAY

#include "error.hpp"
#include "globals.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <type_traits>
#include <vector>

namespace mfem
{

template <typename T> void Swap(T &a, T &b) { std::swap(a, b); }

// Resizable host storage for trivial mesh records. A view borrows its buffer
// until it grows, at which point it takes a private copy. New slots are
// intentionally uninitialized: readers and connectivity builders fill them.
template <class T>
class Array
{
   static_assert(std::is_trivial<T>::value, "Array requires trivial records");
   std::unique_ptr<T[]> owner;
   T *data = nullptr;
   int64_t size = 0;
   int64_t capacity = 0;

public:
   Array() = default;
   explicit Array(int64_t n) { SetSize(n); }
   Array(T *buffer, int64_t n, bool own = false) { MakeRef(buffer, n, own); }
   Array(const Array &other) { other.Copy(*this); }
   Array(Array &&other) noexcept { SwapWith(other); }
   Array(std::initializer_list<T> values) : Array(int64_t(values.size()))
   { std::copy(values.begin(), values.end(), data); }

   void SwapWith(Array &b) noexcept
   {
      owner.swap(b.owner);
      std::swap(data, b.data);
      std::swap(size, b.size);
      std::swap(capacity, b.capacity);
   }
   Array &operator=(const Array &other) { other.Copy(*this); return *this; }
   void operator=(const T &value) { std::fill(begin(), end(), value); }
   void Copy(Array &dest) const
   {
      if (&dest == this) { return; }
      dest.SetSize(size);
      dest.Assign(data);
   }
   void Assign(const T *src)
   {
      if (size) { std::memmove(data, src, size * sizeof(T)); }
   }
   void MakeRef(T *buffer, int64_t n, bool own = false)
   {
      owner.reset(own ? buffer : nullptr);
      data = buffer;
      size = capacity = n;
   }
   void DeleteAll() { MakeRef(nullptr, 0); }

   int64_t Size() const { return size; }
   int64_t Capacity() const { return capacity; }
   bool IsEmpty() const { return !size; }
   void Reserve(int64_t n)
   {
      if (n <= capacity) { return; }
      const auto limit = std::numeric_limits<int64_t>::max() / int64_t(sizeof(T));
      MFEM_VERIFY(n <= limit, "Array capacity exceeds addressable memory");
      n = std::max(n, capacity <= limit/2 ? 2*capacity : capacity);
      std::unique_ptr<T[]> next(new T[n]);
      if (size) { std::memcpy(next.get(), data, size * sizeof(T)); }
      owner = std::move(next);
      data = owner.get();
      capacity = n;
   }
   void SetSize(int64_t n)
   {
      MFEM_ASSERT(n >= 0, "Negative array size");
      Reserve(n);
      size = n;
   }
   void SetSize(int64_t n, const T &value)
   {
      const int64_t old = size;
      SetSize(n);
      if (n > old) { std::fill(data + old, end(), value); }
   }
   int64_t Append(T value)
   {
      SetSize(size + 1);
      data[size-1] = value;
      return size;
   }
   int64_t Append(const T *values, int64_t count)
   {
      if (!count) { return size; }
      const int64_t old = size;
      SetSize(size + count);
      std::memcpy(data + old, values, count * sizeof(T));
      return size;
   }
   int64_t Append(const Array &other)
   {
      if (this == &other) { Reserve(2*size); }
      return Append(other.data, other.size);
   }

   operator T *() { return data; }
   operator const T *() const { return data; }
   T *GetData() { return data; }
   const T *GetData() const { return data; }
   T *begin() { return data; }
   const T *begin() const { return data; }
   T *end() { return data + size; }
   const T *end() const { return data + size; }
   T &operator[](int64_t i) { MFEM_ASSERT_INDEX_IN_RANGE(i, 0, size); return data[i]; }
   const T &operator[](int64_t i) const { MFEM_ASSERT_INDEX_IN_RANGE(i, 0, size); return data[i]; }
   T &Last() { return (*this)[size-1]; }
   const T &Last() const { return (*this)[size-1]; }
   void DeleteLast() { if (size) { --size; } }
   void DeleteFirst(const T &value)
   {
      auto it = std::find(begin(), end(), value);
      if (it != end()) { std::move(it+1, end(), it); --size; }
   }
   int64_t Find(const T &value) const
   {
      const auto it = std::find(begin(), end(), value);
      return it == end() ? -1 : it - begin();
   }
   int64_t FindSorted(const T &value) const
   {
      const auto it = std::lower_bound(begin(), end(), value);
      return it != end() && *it == value ? it - begin() : -1;
   }
   int64_t Union(const T &value)
   {
      const auto i = Find(value);
      return i < 0 ? Append(value)-1 : i;
   }
   T Max() const { return *std::max_element(begin(), end()); }
   T Min() const { return *std::min_element(begin(), end()); }
   void Sort() { std::sort(begin(), end()); }
   void Unique() { if (size) { size = std::unique(begin(), end()) - begin(); } }
   void Print(std::ostream &out = mfem::out, int64_t width = 4) const;
   void Load(std::istream &in, int64_t fmt = 0);
   void Load(int64_t n, std::istream &in) { SetSize(n); Load(in, 1); }
};

template <class T> void Swap(Array<T> &a, Array<T> &b) { a.SwapWith(b); }

template <class T>
bool operator==(const Array<T> &a, const Array<T> &b)
{ return a.Size() == b.Size() && std::equal(a.begin(), a.end(), b.begin()); }

template <class T>
bool operator!=(const Array<T> &a, const Array<T> &b) { return !(a == b); }

// Indexed blocks keep pointers into adjacency lists stable as nodes are appended.
template <class T>
class BlockArray
{
   static constexpr int64_t block_size = 16*1024;
   std::vector<std::unique_ptr<T[]>> blocks;
   int64_t size = 0;
public:
   int64_t Append()
   {
      if (size % block_size == 0) { blocks.emplace_back(new T[block_size]); }
      return size++;
   }
   int64_t Append(const T &value)
   {
      const auto index = Append();
      (*this)[index] = value;
      return index;
   }
   T &operator[](int64_t i) { return blocks[i/block_size][i%block_size]; }
   const T &operator[](int64_t i) const { return blocks[i/block_size][i%block_size]; }
};

template <class T>
void Array<T>::Print(std::ostream &os, int64_t width) const
{
   for (int64_t i = 0; i < size; i++)
   {
      os << data[i];
      if ( !((i+1) % width) || i+1 == size )
      {
         os << '\n';
      }
      else
      {
         os << " ";
      }
   }
}

template <class T>
void Array<T>::Load(std::istream &in, int64_t fmt)
{
   if (fmt == 0)
   {
      int64_t new_size;
      in >> new_size;
      SetSize(new_size);
   }
   for (int64_t i = 0; i < size; i++)
   {
      in >> operator[](i);
   }
}

} // namespace mfem

#endif
