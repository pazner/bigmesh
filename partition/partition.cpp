#include "image_mesh.hpp"
#include "optparser.hpp"
#include "tic_toc.hpp"

#ifdef BIGMESH_USE_KAMINPAR
#include <kaminpar.h>
#endif

#include <sys/stat.h>  // mkdir
#include <unistd.h>    // isatty
#include <iostream>
#include <fstream>
#include <mutex>
#include <thread>
#include <vector>

using namespace std;
using namespace mfem;

#ifdef BIGMESH_USE_KAMINPAR
static int64_t PartitionWithKaMinPar(Table &graph, int64_t np, int workers,
                                     Array<int64_t> &parts)
{
   using namespace kaminpar::shm;
   // The caller discards the CSR after partitioning, so KaMinPar can borrow
   // and reorder it. The rank writer only needs the returned element labels.
   static_assert(std::is_same_v<EdgeID, std::make_unsigned_t<int64_t>> &&
                 std::is_same_v<NodeID, EdgeID> && sizeof(EdgeWeight) == 8);
   const auto n = static_cast<size_t>(graph.Size());
   const auto m = static_cast<size_t>(graph.GetI()[n]);
   if (!m)
   {
      for (size_t i = 0; i < n; ++i) { parts[i] = i % np; }
      return 0;
   }
   kaminpar::KaMinPar partitioner(workers, create_default_context());
   partitioner.set_output_level(kaminpar::OutputLevel::QUIET);
   partitioner.borrow_and_mutate_graph(
      {reinterpret_cast<EdgeID *>(graph.GetI()), n+1},
      {reinterpret_cast<NodeID *>(graph.GetJ()), m});
   Array<BlockID> labels(n);
   const auto cut = partitioner.compute_partition(np, 0.03, {labels.GetData(), n});
   std::copy(labels.begin(), labels.end(), parts.begin());
   return cut;
}
#endif

void SavePartitionedMesh(const string &prefix, const MeshPartitioner &partitioner,
                         int np, int workers)
{
   const bool terminal = isatty(STDOUT_FILENO);
   int completed = 0;
   mutex progress_mutex;
   auto show_progress = [&]()
   {
      if (terminal) { cout << '\r'; }
      cout << "Partition files written " << completed << '/' << np
           << " (" << 100LL * completed / np << "%)";
      if (!terminal || completed == np) { cout << '\n'; }
      cout << flush;
   };
   show_progress();

   auto write_parts = [&](int worker)
   {
      for (int64_t i = worker; i < np; i += workers)
      {
         const string filename = MakeParFilename(prefix + ".mesh.", i);
         ofstream f(filename);
         MFEM_VERIFY(f, "Could not open " << filename);
         f.precision(16);
         partitioner.WritePart(i, f);
         f.close();
         MFEM_VERIFY(f, "Could not write " << filename);

         lock_guard<mutex> lock(progress_mutex);
         ++completed;
         // Keep batch logs to one update per 10% milestone.
         if (terminal || 10LL * completed / np != 10LL * (completed - 1) / np)
         {
            show_progress();
         }
      }
   };
   vector<thread> threads;
   for (int i = 1; i < workers; ++i) { threads.emplace_back(write_parts, i); }
   write_parts(0);
   for (auto &t : threads) { t.join(); }
}

int main(int argc, char *argv[])
{
   string mesh_file = "";
   string backend = "metis";
   string dir = "PartitionedMesh";
   int np = 1;
   int workers = max(1u, min(16u, thread::hardware_concurrency()));

   OptionsParser args(argc, argv);
   args.AddOption(&mesh_file, "-m", "--mesh",
                  "Mesh file, PGM pixel mask (.pgm), or 3D NRRD voxel mask (.nrrd, .nhdr).");
   args.AddOption(&np, "-np", "--n-partitions", "Number of mesh partitions.");
   args.AddOption(&dir, "-d", "--dir", "Data directory.");
   args.AddOption(&workers, "-j", "--workers", "Workers for adjacency, KaMinPar, and rank-file output.");
   args.AddOption(&backend, "-p", "--partitioner", "Graph partitioner: metis or kaminpar.");
   args.ParseCheck();
   Mesh::GraphPartitioner partition_graph = nullptr;
   if (backend == "kaminpar")
   {
#ifdef BIGMESH_USE_KAMINPAR
      partition_graph = PartitionWithKaMinPar;
#else
      cerr << "KaMinPar support requires KAMINPAR_DIR in Make.user. Rebuild partition/partition.\n";
      return 1;
#endif
   }
   else if (backend != "metis")
   {
      cerr << "Unknown graph partitioner: " << backend << '\n';
      return 1;
   }

   MFEM_VERIFY(!mesh_file.empty(), "Must provide input mesh file.");
   MFEM_VERIFY(np > 0 && workers > 0, "Partition and worker counts must be positive.");

   int err_flag = mkdir(dir.c_str(), 0777);
   err_flag = (err_flag && (errno != EEXIST)) ? 1 : 0;
   MFEM_VERIFY(err_flag == 0, "Could not create directory " << dir)

   cout << "\n";
   tic_toc.Restart();
   cout << "Reading fine mesh... " << flush;
   Mesh mesh = ReadPartitionMesh(mesh_file);
   cout << "Done. " << tic_toc.RealTime() << endl;

   // Partition the fine mesh
   tic_toc.Restart();
   cout << "Building adjacency... " << flush;
   mesh.BuildGraph(false, nullptr, workers);
   cout << "Done. " << tic_toc.RealTime() << endl;
   tic_toc.Restart();
   cout << "Partitioning... " << flush;
   auto partitioning = mesh.GeneratePartitioning(np, workers, partition_graph);
   cout << "Done. " << tic_toc.RealTime() << endl;

   tic_toc.Restart();
   workers = min(np, workers);
   cout << "Saving with " << workers << (workers == 1 ? " worker" : " workers")
        << "..." << endl;
   MeshPartitioner partitioner(mesh, np, partitioning);
   cout << "Built partition tables in " << tic_toc.RealTime() << " s." << endl;
   SavePartitionedMesh(dir + "/partitioned", partitioner, np, workers);
   cout << "Done. " << tic_toc.RealTime() << endl;

   return 0;
}
