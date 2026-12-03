-include Make.user

CPPFLAGS += -I. -I$(METIS_DIR)/include -MMD -MP
CXXFLAGS += -std=c++17 -O3 -g -pthread
LDLIBS += -L$(METIS_DIR)/lib -lmetis

core := $(patsubst %.cpp,%.o,$(wildcard *.cpp))
voxel := $(patsubst %.cpp,%.o,$(wildcard voxel/*.cpp))

libbigmesh.a: $(core)
	$(RM) $@
	$(AR) rcs $@ $^

# GNU make's built-in C++ rule compiles both sets of objects.
$(core) $(voxel): makefile $(wildcard Make.user)

voxel/preprocess: $(voxel) libbigmesh.a
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

ifdef KAMINPAR_DIR
KAMINPAR_LIBDIR ?= $(KAMINPAR_DIR)/lib
ka_flags := -std=c++20 -I$(KAMINPAR_DIR)/include -DBIGMESH_USE_KAMINPAR \
            -DKAMINPAR_64BIT_NODE_IDS -DKAMINPAR_64BIT_EDGE_IDS -DKAMINPAR_64BIT_WEIGHTS
ka_libs := -L$(KAMINPAR_LIBDIR) -Wl,-rpath,$(abspath $(KAMINPAR_LIBDIR)) -lKaMinPar
endif

partition/partition: partition/partition.cpp libbigmesh.a
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ka_flags) $(LDFLAGS) -o $@ $< libbigmesh.a $(LDLIBS) $(ka_libs)

.PHONY: clean
clean:
	$(RM) $(core) $(core:.o=.d) libbigmesh.a partition/partition partition/partition.d
	$(MAKE) -C voxel clean

-include $(core:.o=.d) $(voxel:.o=.d) partition/partition.d
