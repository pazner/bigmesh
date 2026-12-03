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

// Adapted from MFEM mesh/gmsh.cpp at dfa8f4edb44553e1bbfab196b559d64292c1dac6.
// Partition files store corner connectivity and straight-sided geometry.

#include "mesh.hpp"
#include "text.hpp"

#include <unordered_map>

using namespace std;

namespace mfem
{

namespace
{

/// Skip ahead in the input stream until the next section, which opens on a new
/// line beginning with $ (but not beginning with $End, which ends the previous
/// section).
static string GoToNextSection(istream &input)
{
   string line;
   while (getline(input, line))
   {
      filter_dos(line);
      // Find the next line that starts with '$', but does not start with "$End"
      if (line.size() >= 1 &&
          line[0] == '$' &&
          (line.size() < 4 || line.compare(1, 3, "End") != 0))
      {
         return line.substr(1, string::npos);
      }
   }
   return "";
}

struct ElementType
{
   Geometry::Type geometry = Geometry::INVALID;
   int nodes = 0;
};

// Gmsh type numbers and record lengths, including the non-corner nodes.
const ElementType &GmshElementType(int64_t code)
{
   static const auto types = []
   {
      array<ElementType, 125> table{};
      auto add = [&](Geometry::Type geometry, initializer_list<pair<int,int>> entries)
      {
         for (auto [type, nodes] : entries) { table[type] = {geometry, nodes}; }
      };
      add(Geometry::POINT, {{15,1}});
      add(Geometry::SEGMENT, {{1,2}, {8,3}, {26,4}, {27,5}, {28,6},
                              {62,7}, {63,8}, {64,9}, {65,10}, {66,11}});
      add(Geometry::TRIANGLE, {{2,3}, {9,6}, {20,9}, {21,10}, {22,12},
                               {23,15}, {24,15}, {25,21}, {42,28}, {43,36},
                               {44,45}, {45,55}, {46,66}});
      add(Geometry::SQUARE, {{3,4}, {10,9}, {16,8}, {36,16}, {37,25},
                             {38,36}, {47,49}, {48,64}, {49,81}, {50,100}, {51,121}});
      add(Geometry::TETRAHEDRON, {{4,4}, {11,10}, {29,20}, {30,35}, {31,56},
                                  {71,84}, {72,120}, {73,165}, {74,220}, {75,286}});
      add(Geometry::CUBE, {{5,8}, {12,27}, {17,20}, {92,64}, {93,125},
                           {94,216}, {95,343}, {96,512}, {97,729}, {98,1000}});
      add(Geometry::PRISM, {{6,6}, {13,18}, {18,15}, {90,40}, {91,75},
                            {106,126}, {107,196}, {108,288}, {109,405}, {110,550}});
      add(Geometry::PYRAMID, {{7,5}, {14,14}, {19,13}, {118,30}, {119,55},
                              {120,91}, {121,140}, {122,204}, {123,285}, {124,385}});
      return table;
   }();
   MFEM_VERIFY(code >= 0 && uint64_t(code) < types.size() &&
               types[code].geometry != Geometry::INVALID,
               "Unsupported Gmsh element type " << code);
   return types[code];
}

} // namespace

class Mesh::GmshReader
{
   istream &input;
   Mesh &mesh;
   bool binary = false;
   bool version4 = false;
   int data_size = 0;

   unordered_map<uint64_t, int64_t> vertex_map;
   array<unordered_map<int, int>, 4> entity_physical_tag;
   unordered_map<int, unordered_map<int64_t, string>> phys_names_by_dim;
   array<vector<unique_ptr<Element>>, 4> elems_by_dim;
   double min_coord[3], max_coord[3];
   bool has_positive_attrs = false;
   bool has_non_positive_attrs = false;

   template <typename T>
   T Read(bool raw)
   {
      T value{};
      if (raw) { input.read(reinterpret_cast<char*>(&value), sizeof(value)); }
      else { input >> value; }
      MFEM_VERIFY(input, "Invalid or truncated Gmsh record.");
      return value;
   }

   // MSH 2.2 uses 32-bit binary integers. Accept wide tags in text files.
   int64_t Int2() { return binary ? Read<int32_t>(true) : Read<int64_t>(false); }

   // MSH 4.1 stores counts and tags as size_t with the width in $MeshFormat.
   uint64_t Size4()
   {
      if (binary && data_size == 4) { return Read<uint32_t>(true); }
      return Read<uint64_t>(binary);
   }

   void EndLine()
   {
      string line;
      getline(input, line);
      MFEM_VERIFY(input && line.find_first_not_of(" \t\r") == string::npos,
                  "Expected a newline in Gmsh mesh.");
   }

   void ReadPhysicalNames()
   {
      const auto count = Read<int>(false);
      for (int i = 0; i < count; ++i)
      {
         const int dim = Read<int>(false);
         const auto tag = Read<int64_t>(false);
         string name;
         getline(input, name);
         const auto first = name.find_first_not_of(" \t");
         const auto last = name.find_last_not_of(" \t\r");
         MFEM_VERIFY(first != string::npos && last != string::npos && first <= last,
                     "Missing Gmsh physical name.");
         name = name.substr(first, last - first + 1);
         if (name.size() >= 2 && (name.front() == '"' || name.front() == '\'') &&
             name.back() == name.front()) { name = name.substr(1, name.size() - 2); }
         phys_names_by_dim[dim][tag] = name;
      }
   }

   void AddPhysicalNames(int dimension, AttributeSets &sets)
   {
      for (const auto &[attribute, name] : phys_names_by_dim[dimension])
      {
         sets[name].push_back(attribute);
      }
      for (auto &entry : sets) { std::sort(entry.second.begin(), entry.second.end()); }
   }

   void AddElements(int dimension, Array<Element*> &elements)
   {
      auto &source = elems_by_dim[dimension];
      elements.SetSize(source.size());
      for (int64_t i = 0; i < elements.Size(); ++i)
      {
         elements[i] = source[i].release();
      }
   }

   void ReadElement(const ElementType &type, int64_t attribute)
   {
      unique_ptr<Element> e(mesh.NewElement(type.geometry));
      const int corners = e->GetNVertices();
      int64_t *vertices = e->GetVertices();
      for (int i = 0; i < type.nodes; ++i)
      {
         const uint64_t tag = version4 ? Size4() : Int2();
         const auto it = vertex_map.find(tag);
         MFEM_VERIFY(it != vertex_map.end(), "Unknown Gmsh node tag " << tag);
         if (i < corners) { vertices[i] = it->second; }
      }
      if (attribute < 1) { has_non_positive_attrs = true; attribute = 1; }
      else { has_positive_attrs = true; }
      e->SetAttribute(attribute);
      elems_by_dim[Geometry::Dimension[type.geometry]].push_back(std::move(e));
   }

   void AllocateVertices(uint64_t count)
   {
      MFEM_VERIFY(count > 0 && count <= numeric_limits<int64_t>::max()/sizeof(Vertex),
                  "Invalid Gmsh node count " << count);
      mesh.NumOfVertices = count;
      mesh.vertices.SetSize(count);
      vertex_map.reserve(count);
   }

   void AddNodeTag(uint64_t tag, int64_t index)
   {
      MFEM_VERIFY(tag && vertex_map.emplace(tag, index).second,
                  "Zero or duplicate Gmsh node tag " << tag);
   }

   void ReadVertex(int64_t index)
   {
      Vertex &v = mesh.vertices[index];
      for (int d = 0; d < 3; ++d)
      {
         v(d) = Read<double>(binary);
         if (index == 0) { min_coord[d] = max_coord[d] = v(d); }
         else
         {
            min_coord[d] = min(min_coord[d], v(d));
            max_coord[d] = max(max_coord[d], v(d));
         }
      }
   }

   void ReadNodes2()
   {
      const auto count = Read<int64_t>(false);
      EndLine();
      AllocateVertices(count);
      for (int64_t i = 0; i < count; ++i)
      {
         AddNodeTag(Int2(), i);
         ReadVertex(i);
      }
   }

   void ReadElements2()
   {
      int64_t remaining = Read<int64_t>(false);
      MFEM_VERIFY(remaining >= 0, "Invalid Gmsh element count.");
      EndLine();
      while (remaining > 0)
      {
         // Text records begin with the element tag. Binary records sharing
         // a type and tag count are grouped under a single block header.
         if (!binary) { Int2(); }
         const auto &type = GmshElementType(Int2());
         const int64_t count = binary ? Int2() : 1;
         const int64_t tags = Int2();
         MFEM_VERIFY(count > 0 && count <= remaining && tags >= 0,
                     "Invalid Gmsh element block.");
         for (int64_t i = 0; i < count; ++i)
         {
            if (binary) { Int2(); } // element tag
            const auto attribute = tags ? Int2() : 0;
            for (int64_t j = 1; j < tags; ++j) { Int2(); }
            ReadElement(type, attribute);
         }
         remaining -= count;
      }
   }

   void ReadEntities4()
   {
      uint64_t counts[4];
      for (auto &count : counts) { count = Size4(); }
      for (int d = 0; d <= 3; ++d)
      {
         for (uint64_t i = 0; i < counts[d]; ++i)
         {
            const auto tag = Read<int32_t>(binary);
            for (int j = 0; j < (d == 0 ? 3 : 6); ++j) { Read<double>(binary); }
            const auto physical_tags = Size4();
            for (uint64_t j = 0; j < physical_tags; ++j)
            {
               entity_physical_tag[d][tag] = Read<int32_t>(binary);
            }
            if (d > 0)
            {
               const auto bounding_entities = Size4();
               for (uint64_t j = 0; j < bounding_entities; ++j) { Read<int32_t>(binary); }
            }
         }
      }
   }

   void ReadNodes4()
   {
      const auto blocks = Size4();
      const auto total = Size4();
      Size4(); Size4(); // min and max node tags
      AllocateVertices(total);
      uint64_t offset = 0;
      for (uint64_t b = 0; b < blocks; ++b)
      {
         const auto dim = Read<int32_t>(binary);
         Read<int32_t>(binary); // entity tag
         const auto parametric = Read<int32_t>(binary);
         const auto count = Size4();
         MFEM_VERIFY(count <= total - offset && dim >= 0 && dim <= 3 &&
                     (parametric == 0 || parametric == 1), "Invalid Gmsh node block.");
         for (uint64_t i = 0; i < count; ++i) { AddNodeTag(Size4(), offset + i); }
         for (uint64_t i = 0; i < count; ++i)
         {
            ReadVertex(offset + i);
            for (int j = 0; j < parametric * dim; ++j) { Read<double>(binary); }
         }
         offset += count;
      }
      MFEM_VERIFY(offset == total, "Gmsh node count does not match its blocks.");
   }

   void ReadElements4()
   {
      const auto blocks = Size4();
      auto remaining = Size4();
      Size4(); Size4(); // min and max element tags
      for (uint64_t b = 0; b < blocks; ++b)
      {
         const auto dim = Read<int32_t>(binary);
         const auto entity = Read<int32_t>(binary);
         const auto &type = GmshElementType(Read<int32_t>(binary));
         const auto count = Size4();
         MFEM_VERIFY(count <= remaining && dim == Geometry::Dimension[type.geometry],
                     "Invalid Gmsh element block.");
         const int attribute = entity_physical_tag[dim][entity];
         for (uint64_t i = 0; i < count; ++i)
         {
            Size4(); // element tag
            ReadElement(type, attribute);
         }
         remaining -= count;
      }
      MFEM_VERIFY(remaining == 0, "Gmsh element count does not match its blocks.");
   }

public:
   GmshReader(istream &in, Mesh &m) : input(in), mesh(m)
   {
      string version;
      input >> version;
      MFEM_VERIFY(version == "2.2" || version == "4.1",
                  "Unsupported Gmsh version " << version << " (expected 2.2 or 4.1)");
      version4 = version == "4.1";
      binary = Read<bool>(false);
      data_size = Read<int>(false);
      MFEM_VERIFY(data_size == 8 || (version4 && data_size == 4),
                  "Unsupported Gmsh data size " << data_size);
      EndLine();
      if (binary)
      {
         MFEM_VERIFY(Read<int32_t>(true) == 1, "Incompatible Gmsh endianness.");
      }

      for (string section = GoToNextSection(input); !section.empty();
           section = GoToNextSection(input))
      {
         if (section == "Nodes")
         {
            MFEM_VERIFY(vertex_map.empty(), "Repeated Gmsh Nodes section.");
            if (version4) { ReadNodes4(); } else { ReadNodes2(); }
         }
         else if (section == "Elements")
         {
            if (version4) { ReadElements4(); } else { ReadElements2(); }
         }
         else if (version4 && section == "Entities") { ReadEntities4(); }
         else if (section == "PhysicalNames") { ReadPhysicalNames(); }
         else if (section == "Periodic")
         {
            const auto links = version4 ? Size4() : Read<int64_t>(false);
            MFEM_VERIFY(links == 0, "Periodic Gmsh geometry requires a nodal field "
                        "which the partition writer cannot represent.");
         }
         else { continue; }
         string end;
         input >> end;
         MFEM_VERIFY(end == "$End" + section, "Missing $End" << section);
      }

      MFEM_VERIFY(!(has_positive_attrs && has_non_positive_attrs),
                  "Gmsh mesh mixes positive and non-positive physical attributes.");
      if (has_non_positive_attrs)
      {
         MFEM_WARNING("Setting all non-positive Gmsh attributes to 1.");
      }
      mesh.Dim = 3;
      while (mesh.Dim > 0 && elems_by_dim[mesh.Dim].empty()) { --mesh.Dim; }
      MFEM_VERIFY(mesh.Dim > 0, "Gmsh mesh has no elements of positive dimension.");
      AddElements(mesh.Dim, mesh.elements);
      AddElements(mesh.Dim - 1, mesh.boundary);
      mesh.NumOfElements = mesh.elements.Size();
      mesh.NumOfBdrElements = mesh.boundary.Size();
      // Gmsh always gives XYZ. Keep significant axes even for an embedded
      // curve or a surface at a constant offset from the coordinate plane.
      double extent = 0.0;
      for (int d = 0; d < 3; ++d) { extent = max(extent, max_coord[d] - min_coord[d]); }
      mesh.spaceDim = mesh.Dim;
      for (int d = mesh.Dim; d < 3; ++d)
      {
         if (max(abs(min_coord[d]), abs(max_coord[d])) > 1e-14 * extent)
         {
            mesh.spaceDim = d + 1;
         }
      }
      AddPhysicalNames(mesh.Dim, mesh.attribute_sets);
      AddPhysicalNames(mesh.Dim - 1, mesh.bdr_attribute_sets);
   }
};

void Mesh::ReadGmshMesh(istream &input)
{
   GmshReader(input, *this);
   CompactUnusedVertices();
}

} // namespace mfem
