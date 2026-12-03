#ifndef BIGMESH_PARTITION_IMAGE_MESH_HPP
#define BIGMESH_PARTITION_IMAGE_MESH_HPP

#include "mesh.hpp"
#include "text.hpp"
#ifdef MFEM_USE_ZLIB
#include "zstr.hpp"
#endif
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <unordered_map>

namespace
{
using namespace mfem;
using namespace std;

struct ImageGrid
{
   array<int64_t,3> size{1,1,1};
   using Point = array<real_t,3>;
   Point corner{};
   array<Point,3> step{{{1,0,0}, {0,1,0}, {0,0,1}}};
};

class ImageMesh : public Mesh
{
public:
   template <typename ReadSample>
   ImageMesh(int dim, const ImageGrid &grid, ReadSample occupied) : Mesh(dim)
   {
      const auto &n = grid.size;
      // Bound both the sample count and the lattice indices used below.
      int64_t lattice_size = 1;
      for (int d = 0; d < dim; ++d)
      {
         MFEM_VERIFY(n[d] > 0 && n[d] < numeric_limits<int64_t>::max()/lattice_size,
                     "Invalid image dimensions.");
         lattice_size *= n[d] + 1;
      }

      const auto &a = grid.step[0], &b = grid.step[1], &c = grid.step[2];
      const real_t det = a[0]*(b[1]*c[2] - b[2]*c[1]) +
                         a[1]*(b[2]*c[0] - b[0]*c[2]) +
                         a[2]*(b[0]*c[1] - b[1]*c[0]);
      MFEM_VERIFY(isfinite(det) && det != 0, "Degenerate image grid.");

      // Only two adjacent planes can share vertices during a raster scan.
      unordered_map<int64_t,int64_t> plane[2];
      static constexpr int dx[] = {0,1,1,0}, dy[] = {0,0,1,1};
      for (int64_t z = 0; z < n[2]; ++z)
      {
         for (int64_t y = 0; y < n[1]; ++y)
         {
            for (int64_t x = 0; x < n[0]; ++x)
            {
               if (!occupied()) { continue; }
               int64_t verts[8];
               for (int v = 0; v < (1 << dim); ++v)
               {
                  const int64_t i = x + dx[v%4], j = y + dy[v%4];
                  const int k = v/4;
                  auto entry = plane[k].try_emplace(i + (n[0]+1)*j);
                  if (entry.second)
                  {
                     ImageGrid::Point p;
                     for (int d = 0; d < dim; ++d)
                     {
                        p[d] = grid.corner[d] + i*a[d] + j*b[d] + (z+k)*c[d];
                     }
                     entry.first->second = AddVertex(p.data());
                  }
                  verts[v] = entry.first->second;
               }
               if (dim == 2) { AddQuad(verts, 1); }
               else
               {
                  // Keep MFEM's positive orientation on reflected NRRD grids.
                  if (det < 0) { swap_ranges(verts, verts+4, verts+4); }
                  AddHex(verts, 1);
               }
            }
         }
         plane[0].swap(plane[1]);
         plane[1].clear();
      }
      generate_boundary_before_marking = true;
   }
};

Mesh ReadPGM(istream &in)
{
   string magic;
   in >> magic;
   MFEM_VERIFY(magic == "P2" || magic == "P5", "Expected a P2 or P5 PGM.");
   auto number = [&]()
   {
      skip_comment_lines(in, '#');
      int64_t value;
      MFEM_VERIFY(in >> value, "Missing or invalid PGM number.");
      return value;
   };
   ImageGrid grid;
   grid.size[0] = number();
   grid.size[1] = number();
   MFEM_VERIFY(grid.size[0] > 0, "Invalid PGM width.");
   grid.step[0][0] = grid.step[1][1] = 1.0/grid.size[0];
   const int64_t maxval = number();
   MFEM_VERIFY(maxval > 0 && maxval <= 65535, "Invalid PGM maximum value.");
   const bool binary = magic == "P5";
   if (binary)
   {
      // Consume the header delimiter only. A raster byte can be whitespace.
      const int sep = in.get();
      MFEM_VERIFY(isspace(sep), "Missing PGM raster delimiter.");
      if (sep == '\r' && in.peek() == '\n') { in.get(); }
   }
   return ImageMesh(2, grid, [&]()
   {
      int64_t v;
      if (!binary) { v = number(); }
      else
      {
         v = in.get();
         if (maxval > 255) { v = 256*v + in.get(); }
         MFEM_VERIFY(in, "Truncated PGM raster.");
      }
      MFEM_VERIFY(v >= 0 && v <= maxval, "PGM sample outside declared range.");
      return v != 0;
   });
}

string Lowercase(string s)
{
   for (char &c : s) { c = static_cast<char>(tolower(static_cast<unsigned char>(c))); }
   return s;
}

string Trim(const string &s)
{
   const auto first = s.find_first_not_of(" \t\r");
   return first == string::npos ? "" : s.substr(first, s.find_last_not_of(" \t\r")-first+1);
}

ImageGrid::Point ReadNrrdVector(istream &in)
{
   ImageGrid::Point v;
   char left, comma1, comma2, right;
   MFEM_VERIFY(in >> left >> v[0] >> comma1 >> v[1] >> comma2 >> v[2] >> right &&
               left == '(' && comma1 == ',' && comma2 == ',' && right == ')' &&
               isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]),
               "Expected a three-component NRRD space vector.");
   return v;
}

int NrrdSampleBytes(const string &type)
{
   static const map<string,int> widths =
   {
      {"signed char",1}, {"int8",1}, {"int8_t",1}, {"uchar",1},
      {"unsigned char",1}, {"uint8",1}, {"uint8_t",1},
      {"short",2}, {"short int",2}, {"signed short",2}, {"signed short int",2},
      {"int16",2}, {"int16_t",2}, {"ushort",2}, {"unsigned short",2},
      {"unsigned short int",2}, {"uint16",2}, {"uint16_t",2},
      {"int",4}, {"signed int",4}, {"int32",4}, {"int32_t",4}, {"uint",4},
      {"unsigned int",4}, {"uint32",4}, {"uint32_t",4}, {"float",4},
      {"longlong",8}, {"long long",8}, {"long long int",8}, {"signed long long",8},
      {"signed long long int",8}, {"int64",8}, {"int64_t",8}, {"ulonglong",8},
      {"unsigned long long",8}, {"unsigned long long int",8}, {"uint64",8},
      {"uint64_t",8}, {"double",8}
   };
   const auto it = widths.find(type);
   MFEM_VERIFY(it != widths.end(), "Unsupported NRRD scalar type: " << type);
   return it->second;
}

Mesh ReadNRRD(ifstream &in, const filesystem::path &path)
{
   string line;
   getline(in, line);
   filter_dos(line);
   MFEM_VERIFY(line.size() == 8 && line.compare(0, 7, "NRRD000") == 0 &&
               line[7] >= '1' && line[7] <= '5', "Invalid NRRD header.");
   map<string,string> fields;
   while (getline(in, line))
   {
      filter_dos(line);
      if (line.empty()) { break; }
      if (line.front() == '#') { continue; }
      const auto pos = line.find(':');
      MFEM_VERIFY(pos != string::npos, "Invalid NRRD header line: " << line);
      if (line.compare(pos, 2, ":=") == 0) { continue; } // User metadata
      fields[Lowercase(Trim(line.substr(0,pos)))] = Trim(line.substr(pos+1));
   }
   MFEM_VERIFY(fields["dimension"] == "3", "Expected a three-dimensional NRRD.");
   ImageGrid grid;
   istringstream sizes(fields["sizes"]);
   MFEM_VERIFY(sizes >> grid.size[0] >> grid.size[1] >> grid.size[2] &&
               (sizes >> ws).eof(), "Expected three NRRD sizes.");
   if (fields.count("space directions"))
   {
      istringstream dirs(fields["space directions"]);
      for (auto &v : grid.step) { v = ReadNrrdVector(dirs); }
      MFEM_VERIFY((dirs >> ws).eof(), "Expected three NRRD space directions.");
   }
   else if (fields.count("spacings"))
   {
      istringstream spacing(fields["spacings"]);
      for (int d = 0; d < 3; ++d)
      {
         MFEM_VERIFY(spacing >> grid.step[d][d], "Invalid NRRD spacings.");
      }
   }
   if (fields.count("space origin"))
   {
      istringstream origin(fields["space origin"]);
      grid.corner = ReadNrrdVector(origin);
      // The space origin is the center of the first sample.
      for (const auto &v : grid.step)
      {
         for (int d = 0; d < 3; ++d) { grid.corner[d] -= 0.5*v[d]; }
      }
   }

   const string type = Lowercase(fields["type"]);
   const int bytes = NrrdSampleBytes(type);
   const string enc = Lowercase(fields["encoding"]);
   const bool ascii = enc == "ascii" || enc == "text" || enc == "txt";
   const bool gzip = enc == "gzip" || enc == "gz";
   MFEM_VERIFY(ascii || enc == "raw" || gzip,
               "Unsupported NRRD encoding: " << enc);
   const string endian = Lowercase(fields["endian"]);
   MFEM_VERIFY(ascii || bytes == 1 || endian == "big" || endian == "little",
               "Expected an endian field for multibyte NRRD data.");
   for (const auto field : {"byte skip", "byteskip", "line skip", "lineskip"})
   {
      MFEM_VERIFY(!fields.count(field) || fields[field] == "0",
                  "Unsupported NRRD " << field << ": " << fields[field]);
   }
   if (fields.count("datafile")) { fields["data file"] = fields["datafile"]; }
   ifstream detached;
   if (fields.count("data file"))
   {
      const auto data_path = path.parent_path() / fields["data file"];
      detached.open(data_path, ios::binary);
      MFEM_VERIFY(detached, "Could not open NRRD data file " << data_path);
   }
   istream &payload = detached.is_open() ? detached : in;
   if (ascii)
   {
      return ImageMesh(3, grid, [&]()
      {
         long double sample;
         MFEM_VERIFY(payload >> sample, "Truncated or invalid NRRD text data.");
         return sample != 0;
      });
   }
#ifdef MFEM_USE_ZLIB
   unique_ptr<zstr::istreambuf> inflater;
   if (gzip)
   {
      inflater = make_unique<zstr::istreambuf>(payload.rdbuf(), 64*1024, false);
   }
   istream data(inflater ? inflater.get() : payload.rdbuf());
#else
   MFEM_VERIFY(!gzip, "Gzip NRRD input requires a build with MFEM_USE_ZLIB.");
   istream &data = payload;
#endif
   const bool floating = type == "float" || type == "double";
   const int sign_byte = endian == "big" ? 0 : bytes-1;
   return ImageMesh(3, grid, [&]()
   {
      unsigned char sample[8];
      MFEM_VERIFY(data.read(reinterpret_cast<char*>(sample), bytes), "Truncated NRRD raster.");
      // Integer zero is all zero bytes in either byte order. Floating point
      // zero can also have its sign bit set.
      if (floating) { sample[sign_byte] &= 0x7f; }
      return any_of(sample, sample+bytes, [](unsigned char b) { return b != 0; });
   });
}

Mesh ReadPartitionMesh(const filesystem::path &path)
{
   const string ext = Lowercase(path.extension().string());
   if (ext == ".pgm" || ext == ".nrrd" || ext == ".nhdr")
   {
      ifstream in(path, ios::binary);
      MFEM_VERIFY(in, "Could not open " << path);
      return ext == ".pgm" ? ReadPGM(in) : ReadNRRD(in, path);
   }
   return Mesh(path.string());
}
}

#endif
