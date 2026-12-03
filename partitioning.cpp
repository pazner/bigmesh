#include "mesh.hpp"
#include "tetrahedron.hpp"

#include <unordered_set>

#include <algorithm>
#include <array>
#include <future>
#include <limits>
#include <thread>

namespace mfem
{
namespace
{
using Vertices = std::array<int64_t, 4>;

int NumSides(const Element &el, int dim)
{
   return dim == 3 ? el.GetNFaces() : dim == 2 ? el.GetNEdges() : 2;
}

int SideVertices(const Element &el, int dim, int side, Vertices &v)
{
   const int64_t *vertices = el.GetVertices();
   if (dim == 1) { v[0] = vertices[side]; return 1; }
   const int64_t *local = dim == 3 ? el.GetFaceVertices(side) : el.GetEdgeVertices(side);
   int n = dim == 3 ? el.GetNFaceVertices(side) : 2;
   for (int i = 0; i < n; ++i) { v[i] = vertices[local[i]]; }
   return n;
}

template <class Function>
void RunWorkers(int workers, const Function &work)
{
   std::vector<std::future<void>> tasks;
   for (int w = 1; w < workers; ++w)
   {
      tasks.emplace_back(std::async(std::launch::async, work, w));
   }
   work(0);
   for (auto &task : tasks) { task.get(); }
}

std::pair<int64_t, int64_t> WorkerRange(int64_t size, int worker, int workers)
{
   const int64_t chunk = size/workers;
   const int64_t begin = chunk*worker + std::min<int64_t>(worker, size%workers);
   return {begin, begin + chunk + (worker < size%workers)};
}

// Bucket by the smallest vertex. Compare all remaining vertices, including
// the fourth on quadrilateral faces, to distinguish faces in mixed meshes.
class FaceIndex
{
   struct Entry
   {
      std::array<int64_t, 3> tail;
      int64_t first_side, next;
   };
   int64_t offset, vertex_count;
   Array<int64_t> head;
   BlockArray<Entry> entries;

public:
   FaceIndex(int64_t nv, int64_t begin, int64_t end)
      : offset(begin), vertex_count(nv), head(end-begin) { head = -1; }
   explicit FaceIndex(int64_t nv) : FaceIndex(nv, 0, nv) {}

   int64_t Find(Vertices v, int n, int64_t new_side = -1)
   {
      std::sort(v.begin(), v.begin() + n);
      MFEM_VERIFY(v[0] >= offset && v[0]-offset < head.Size() && v[n-1] < vertex_count, "Face vertex out of range");
      std::fill(v.begin() + n, v.end(), -1);
      std::array<int64_t, 3> tail = {v[1], v[2], v[3]};
      int64_t &first = head[v[0]-offset];
      for (int64_t i = first; i >= 0; i = entries[i].next)
      {
         if (entries[i].tail == tail) { return entries[i].first_side; }
      }
      if (new_side >= 0) { first = entries.Append({tail, new_side, first}); }
      return -1;
   }
};
}

void Mesh::BuildGraph(bool force_boundary, Array<int64_t> *boundary_side, int workers)
{
   MFEM_VERIFY(!cell_neighbors, "Dual graph already built");
   MFEM_VERIFY(Dim >= 1 && Dim <= 3, "Unsupported mesh dimension");
   MFEM_VERIFY(GetNE() <= std::numeric_limits<int64_t>::max()/8, "Too many elements");
   cell_neighbors.reset(new Table);
   Table &graph = *cell_neighbors;
   graph.MakeI(GetNE());
   MFEM_VERIFY(workers > 0, "Worker count must be positive");
   // Small meshes need no routing or worker threads.
   const unsigned cores = std::thread::hardware_concurrency();
   if (cores) { workers = std::min<unsigned>(workers, cores); }
   workers = std::min<int64_t>(workers, 1 + GetNE()/2048);
   const int64_t span = std::max<int64_t>(1, GetNV()/workers + (GetNV()%workers != 0));
   auto shard = [&](int64_t vertex)
   {
      MFEM_VERIFY(vertex >= 0 && vertex < GetNV(), "Face vertex out of range");
      return int(vertex/span);
   };
   // Each producer owns a consecutive range of cells. Route whole cells when
   // all their vertices belong to one shard (~cell), otherwise route individual
   // sides (8*cell + side).
   using Queues = std::vector<std::vector<int64_t>>;
   std::vector<Queues> queues(workers, Queues(workers));
   RunWorkers(workers, [&](int producer)
   {
      const auto [begin, end] = WorkerRange(GetNE(), producer, workers);
      for (int64_t i = begin; i < end; ++i)
      {
         const Element &el = *GetElement(i);
         const int sides = NumSides(el, Dim);
         graph.AddColumnsInRow(i, sides);
         if (workers == 1) { continue; }
         const auto *ids = el.GetVertices();
         const auto bounds = std::minmax_element(ids, ids+el.GetNVertices());
         const int owner = shard(*bounds.first);
         if (owner == shard(*bounds.second))
         {
            queues[producer][owner].push_back(~i);
            continue;
         }
         Vertices v{};
         for (int f = 0; f < sides; ++f)
         {
            const int n = SideVertices(el, Dim, f, v);
            queues[producer][shard(*std::min_element(v.begin(), v.begin()+n))].push_back(8*i+f);
         }
      }
   });
   graph.MakeJ();
   {
      std::vector<std::unique_ptr<FaceIndex>> indices(workers);
      RunWorkers(workers, [&](int w)
      {
         const int64_t begin = std::min(GetNV(), span*w);
         const int64_t end = begin + std::min(span, GetNV()-begin);
         indices[w] = std::make_unique<FaceIndex>(GetNV(), begin, end);
         FaceIndex &index = *indices[w];
         Vertices v{};
         auto match = [&](int64_t i, const Element &el, int f)
         {
            auto *row = graph.GetRow(i);
            const int n = SideVertices(el, Dim, f, v);
            const int64_t first = index.Find(v, n, 8*i+f);
            row[f] = first < 0 ? -1 : first / 8;
            if (first < 0) { return; }
            int64_t &neighbor = graph.GetRow(first / 8)[first % 8];
            if (neighbor >= 0)
            {
               MFEM_VERIFY(Dim == 1, "More than two elements share a face");
               // The regular mesh reader connects the first and last segment
               // at a branched 1D vertex.
               int endpoint = GetElement(neighbor)->GetVertices()[0] == v[0] ? 0 : 1;
               graph.GetRow(neighbor)[endpoint] = -1;
            }
            neighbor = i;
         };
         auto match_cell = [&](int64_t i)
         {
            const Element &el = *GetElement(i);
            for (int f = 0; f < graph.RowSize(i); ++f) { match(i, el, f); }
         };
         if (workers == 1)
         {
            for (int64_t i = 0; i < GetNE(); ++i) { match_cell(i); }
         }
         else
         {
            // Producer order preserves the first incident side, even for
            // internal boundaries and branched one-dimensional meshes.
            for (auto &producer : queues)
            {
               for (int64_t item : producer[w])
               {
                  if (item < 0) { match_cell(~item); }
                  else { match(item/8, *GetElement(item/8), item%8); }
               }
               std::vector<int64_t>().swap(producer[w]);
            }
         }
      });

      boundary_owner.SetSize(GetNBE());
      if (boundary_side) { boundary_side->SetSize(GetNBE()); }
      RunWorkers(workers, [&](int w)
      {
         Vertices v{};
         const auto [begin, end] = WorkerRange(GetNBE(), w, workers);
         for (int64_t b = begin; b < end; ++b)
         {
            const Element &boundary = *GetBdrElement(b);
            const int n = boundary.GetNVertices();
            MFEM_VERIFY(n >= 1 && n <= 4, "Invalid boundary geometry");
            std::copy_n(boundary.GetVertices(), n, v.begin());
            const int owner_shard = shard(*std::min_element(v.begin(), v.begin()+n));
            const int64_t first = indices[owner_shard]->Find(v, n);
            MFEM_VERIFY(first >= 0, "Boundary element " << b << " has no incident volume element");
            int64_t owner = first / 8;
            const int64_t other = graph.GetRow(owner)[first % 8];
            if (Dim == 3 && other >= 0)
            {
               Vertices base{};
               SideVertices(*GetElement(owner), Dim, first % 8, base);
               const auto start = std::find(base.begin(), base.begin()+n, v[0]) - base.begin();
               if (base[(start+1)%n] != v[1]) { owner = other; }
            }
            boundary_owner[b] = owner;
            if (boundary_side)
            {
               int side = first % 8;
               if (owner != first / 8)
               {
                  const Element &el = *GetElement(owner);
                  auto key = v;
                  std::sort(key.begin(), key.begin() + n);
                  for (side = 0; side < NumSides(el, Dim); ++side)
                  {
                     Vertices other{};
                     if (SideVertices(el, Dim, side, other) != n) { continue; }
                     std::sort(other.begin(), other.begin() + n);
                     if (std::equal(key.begin(), key.begin()+n, other.begin())) { break; }
                  }
                  MFEM_VERIFY(side < NumSides(el, Dim), "Missing boundary side");
               }
               (*boundary_side)[b] = side;
            }
         }
      });
   }

   // Finalize() normally generates missing boundaries when it rebuilds the
   // topology of 2D and tetrahedral meshes after refinement marking.
   const bool generate_bdr = force_boundary || generate_boundary_before_marking ||
                             (GetNBE() == 0 && (Dim == 2 || (Dim == 3 && has_simplices)));
   // In 1D MFEM numbers faces by vertex ID.
   if (Dim == 1 && generate_bdr)
   {
      Array<int64_t> incident(GetNV());
      incident = -1;
      for (int64_t i = 0; i < GetNE(); ++i)
      {
         const int64_t *v = GetElement(i)->GetVertices();
         for (int j = 0; j < 2; ++j)
         {
            auto &side = incident[v[j]];
            side = side == -1 ? 2*i+j : -2;
         }
      }
      for (int64_t v = 0; v < GetNV(); ++v)
      {
         if (incident[v] < 0) { continue; }
         AddBdrPoint(v);
         boundary_owner.Append(incident[v]/2);
         if (boundary_side) { boundary_side->Append(incident[v]%2); }
      }
   }
   if (Dim > 1 && generate_bdr)
   {
      Vertices v{};
      for (int64_t i = 0; i < GetNE(); ++i)
      {
         const int64_t *row = graph.GetRow(i);
         for (int f = 0; f < graph.RowSize(i); ++f)
         {
            if (row[f] >= 0) { continue; }
            int n = SideVertices(*GetElement(i), Dim, f, v);
            Element *b = NewElement(n == 2 ? Geometry::SEGMENT :
                                    n == 3 ? Geometry::TRIANGLE : Geometry::SQUARE);
            b->SetVertices(v.data());
            b->SetAttribute(1);
            AddBdrElement(b);
            boundary_owner.Append(i);
            if (boundary_side) { boundary_side->Append(f); }
         }
      }
   }
   RunWorkers(workers, [&](int w)
   {
      const auto [begin, end] = WorkerRange(GetNE(), w, workers);
      for (int64_t i = begin; i < end; ++i)
      {
         int64_t *row = graph.GetRow(i);
         int64_t *last = row + graph.RowSize(i);
         int64_t *neighbors = std::remove(row, last, -1);
         std::sort(row, neighbors, std::greater<int64_t>());
         std::fill(std::unique(row, neighbors), last, -1);
      }
   });
   graph.CompactRows();
   if (generate_boundary_before_marking) { MarkForRefinement(); }
}

MeshPartitioner::MeshPartitioner(const Mesh &source, int64_t np,
                                 const Array<int64_t> &parts)
   : mesh(source), rank_groups(np)
{
   part_to_element.GroupByRank(parts, np);
   Array<int64_t> boundary_parts(mesh.GetNBE());
   for (int64_t b = 0; b < mesh.GetNBE(); ++b)
   {
      boundary_parts[b] = parts[mesh.boundary_owner[b]];
   }
   part_to_boundary.GroupByRank(boundary_parts, np);
   if (np == 1) { return; }

   // An entity can only be shared if every one of its vertices is shared.
   // Determine that cheaply before indexing any edges or faces.
   constexpr int64_t unseen = -1, shared = -2;
   Array<int64_t> owner(mesh.GetNV());
   owner = unseen;
   for (int64_t i = 0; i < mesh.GetNE(); ++i)
   {
      const Element &el = *mesh.GetElement(i);
      const int64_t *v = el.GetVertices();
      for (int j = 0; j < el.GetNVertices(); ++j)
      {
         auto &rank = owner[v[j]];
         if (rank == unseen) { rank = parts[i]; }
         else if (rank != parts[i]) { rank = shared; }
      }
   }

   struct Candidate
   {
      Vertices vertices;
      std::vector<int64_t> ranks;
      int count;
      bool marked;
   };
   std::map<std::vector<int64_t>, int64_t> group_ids;
   Array<int64_t> interface_cells;
   for (int64_t i = 0; i < mesh.GetNE(); ++i)
   {
      const Element &el = *mesh.GetElement(i);
      const int64_t *v = el.GetVertices();
      if (std::any_of(v, v+el.GetNVertices(), [&](int64_t id) { return owner[id] == shared; }))
      {
         interface_cells.Append(i);
      }
   }
   if (interface_cells.IsEmpty()) { return; }

   for (int dim = 0; dim < mesh.Dimension(); ++dim)
   {
      FaceIndex index(mesh.GetNV());
      std::vector<Candidate> candidates;
      for (int64_t i : interface_cells)
      {
         const Element &el = *mesh.GetElement(i);
         const int64_t *v = el.GetVertices();
         int sides = dim == 0 ? el.GetNVertices() : dim == 1 ? el.GetNEdges() : el.GetNFaces();
         for (int side = 0; side < sides; ++side)
         {
            Vertices nodes{};
            int count;
            if (dim == 0) { nodes[0] = v[side]; count = 1; }
            else { count = SideVertices(el, dim+1, side, nodes); }
            if (!std::all_of(nodes.begin(), nodes.begin()+count,
                             [&](int64_t id) { return owner[id] == shared; })) { continue; }
            int64_t id = index.Find(nodes, count, candidates.size());
            if (id < 0)
            {
               if (count == 2 && nodes[0] > nodes[1]) { std::swap(nodes[0], nodes[1]); }
               id = candidates.size();
               candidates.push_back({nodes, {}, count, false});
            }
            auto &c = candidates[id];
            if (std::find(c.ranks.begin(), c.ranks.end(), parts[i]) == c.ranks.end())
            {
               c.ranks.push_back(parts[i]);
            }
            // Match MFEM's refinement orientation, including tet/prism interfaces
            // where the tetrahedron is the second incident element.
            if (count == 3 && !c.marked && el.GetType() == Element::TETRAHEDRON)
            {
               const auto &tet = static_cast<const Tetrahedron &>(el);
               if (tet.GetRefinementFlag()) { tet.GetMarkedFace(side, c.vertices.data()); }
               c.marked = true;
            }
         }
      }

      // Edges and faces follow their first occurrence in the global cells.
      // Points follow increasing global vertex ID.
      if (dim == 0)
      {
         std::sort(candidates.begin(), candidates.end(), [](const Candidate &a, const Candidate &b)
         { return a.vertices[0] < b.vertices[0]; });
      }
      for (auto &c : candidates)
      {
         if (c.ranks.size() < 2) { continue; }
         std::sort(c.ranks.begin(), c.ranks.end());
         const auto entry = group_ids.emplace(c.ranks, groups.size());
         const auto id = entry.first->second;
         if (entry.second)
         {
            for (const auto rank : c.ranks) { rank_groups[rank].push_back(id); }
            groups.push_back({std::move(c.ranks), {}});
         }
         auto &vertices = groups[id].entities[c.count-1];
         vertices.insert(vertices.end(), c.vertices.begin(), c.vertices.begin()+c.count);
      }
   }
}

void MeshPartitioner::WritePart(int64_t rank, std::ostream &os) const
{
   os << "MFEM mesh v1.2\n";

   os <<
      "\n#\n# MFEM Geometry Types (see mesh/geom.hpp):\n#\n"
      "# POINT       = 0\n"
      "# SEGMENT     = 1\n"
      "# TRIANGLE    = 2\n"
      "# SQUARE      = 3\n"
      "# TETRAHEDRON = 4\n"
      "# CUBE        = 5\n"
      "# PRISM       = 6\n"
      "# PYRAMID     = 7\n"
      "#\n";

   const int dim = mesh.Dimension(), sdim = mesh.SpaceDimension();
   std::vector<int64_t> vertices;
   {
      std::unordered_set<int64_t> used;
      for (int64_t i = 0; i < part_to_element.RowSize(rank); ++i)
      {
         const Element &el = *mesh.GetElement(part_to_element.GetRow(rank)[i]);
         used.insert(el.GetVertices(), el.GetVertices() + el.GetNVertices());
      }
      vertices.assign(used.begin(), used.end());
   }
   std::sort(vertices.begin(), vertices.end());
   auto local = [&](int64_t v) -> int64_t
   {
      auto it = std::lower_bound(vertices.begin(), vertices.end(), v);
      MFEM_VERIFY(it != vertices.end() && *it == v, "Missing local vertex on rank " << rank);
      return it - vertices.begin();
   };
   auto write_elements = [&](const Table &ids, const Array<Element*> &elements)
   {
      os << ids.RowSize(rank) << '\n';
      for (int64_t i = 0; i < ids.RowSize(rank); ++i)
      {
         const Element &el = *elements[ids.GetRow(rank)[i]];
         os << el.GetAttribute() << ' ' << el.GetGeometryType();
         for (int j = 0; j < el.GetNVertices(); ++j) { os << ' ' << local(el.GetVertices()[j]); }
         os << '\n';
      }
   };
   os << "\ndimension\n" << dim << "\n\nelements\n";
   write_elements(part_to_element, mesh.elements);
   os << "\nboundary\n";
   write_elements(part_to_boundary, mesh.boundary);
   os << "\nvertices\n" << vertices.size() << '\n' << sdim << '\n';
   for (const auto id : vertices)
   {
      const auto v = mesh.GetVertex(id);
      os << v[0];
      for (int d = 1; d < sdim; ++d) { os << ' ' << v[d]; }
      os << '\n';
   }
   os << "\nmfem_serial_mesh_end\n";

   const auto &ids = rank_groups[rank];
   os << "\ncommunication_groups\nnumber_of_groups " << ids.size()+1 << "\n\n"
      << "# number of entities in each group, followed by ranks in group\n"
      << "1 " << rank << '\n';
   std::array<int64_t,4> totals{};
   for (auto id : ids)
   {
      const auto &group = groups[id];
      os << group.ranks.size();
      for (auto r : group.ranks) { os << ' ' << r; }
      os << '\n';
      for (int g = 0; g < 4; ++g) { totals[g] += group.entities[g].size()/(g+1); }
   }
   os << "\ntotal_shared_vertices " << totals[0] << '\n';
   if (dim >= 2) { os << "total_shared_edges " << totals[1] << '\n'; }
   if (dim == 3) { os << "total_shared_faces " << totals[2]+totals[3] << '\n'; }
   os << "\n# group 0 has no shared entities\n";
   for (size_t i = 0; i < ids.size(); ++i)
   {
      const auto &entities = groups[ids[i]].entities;
      os << "\n# group " << i+1 << "\nshared_vertices " << entities[0].size() << '\n';
      for (const auto v : entities[0]) { os << local(v) << '\n'; }
      if (dim >= 2)
      {
         const auto &edges = entities[1];
         os << "\nshared_edges " << edges.size()/2 << '\n';
         for (size_t j = 0; j < edges.size(); j += 2)
         { os << local(edges[j]) << ' ' << local(edges[j+1]) << '\n'; }
      }
      if (dim == 3)
      {
         os << "\nshared_faces " << entities[2].size()/3 + entities[3].size()/4 << '\n';
         for (int g : {Geometry::TRIANGLE, Geometry::SQUARE})
         {
            const int corners = Geometry::NumVerts[g];
            const auto &faces = entities[g];
            for (size_t j = 0; j < faces.size(); j += corners)
            {
               os << g;
               for (int k = 0; k < corners; ++k) { os << ' ' << local(faces[j+k]); }
               os << '\n';
            }
         }
      }
   }
   os << "\nmfem_mesh_end\n";
}

} // namespace mfem
