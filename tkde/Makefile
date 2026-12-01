# Build the compiled libraries from source with the flags used for the paper's runs (recorded in each source header and in
# code/engine/iast_engine_tkde.py). Usage:  make            (index, operator, exact engine, fixture-Z control library)
#                                           make diag       (FILT_DIAG build of the index for the floating-point filter probes)
#                                           make clean
# -march=native ties the binaries to the build host's CPU. On the original host (g++ 15.2.0) the index and operator builds were
# bit-for-bit reproducible (sha256 prefixes: libcindex.so 4a8fdff5fa6a, libwop.so 42edc006744f, _iast_engine_tkde.so
# 534deebb5c8c, libcindex_v5_zcapge.so acb27e92e60f); on another host or compiler expect different bytes.
CXX ?= g++
CPP := code/collapse_cpp
ENG := code/engine

all: $(CPP)/libcindex.so $(CPP)/libwop.so $(ENG)/_iast_engine_tkde.so $(CPP)/libcindex_v5_zcapge.so

# global index (cindex.cpp v7k): needs libquadmath for the binary128 cross-check paths
$(CPP)/libcindex.so: $(CPP)/cindex.cpp
	$(CXX) -O3 -march=native -shared -fPIC -o $@ $< -lquadmath

# window operator (wop.cpp v5)
$(CPP)/libwop.so: $(CPP)/wop.cpp
	$(CXX) -O3 -march=native -std=c++17 -shared -fPIC -o $@ $<

# exact IAST engine (referee at every witness; index-free lattice). The Python wrapper compiles it with these flags on first
# use if the library is missing or older than the source; building it here avoids a compile inside a timed run.
$(ENG)/_iast_engine_tkde.so: $(ENG)/iast_engine_tkde.cpp code/baselines/ruptura_finite_pwl.hpp
	$(CXX) -O3 -std=c++17 -shared -fPIC -ffp-contract=off -frounding-math $< -o $@ -lquadmath

# positive control for fixture Z (protocol G7): the index before the strict alive-test fix. Used only through
# CINDEX_LIB=code/collapse_cpp/libcindex_v5_zcapge.so. (The G7 hazard control cindex_v2_firstz.cpp is compiled by
# code/collapse/test_cpp_hazard.py itself into a scratch folder.) It is compiled from a copy named cindex.cpp, as the original
# was, because the source file name is embedded in the binary; this reproduces the original library byte for byte.
$(CPP)/libcindex_v5_zcapge.so: $(CPP)/cindex_v5_zcapge.cpp
	mkdir -p build/v5 && cp $< build/v5/cindex.cpp
	cd build/v5 && $(CXX) -O3 -march=native -shared -fPIC -o libcindex.so cindex.cpp
	cp build/v5/libcindex.so $@

# FILT_DIAG build: records max |binary64 D - binary128 D| over every comparison (code/checks/filter_probe*.py)
diag: $(CPP)/libcindex_diag.so
$(CPP)/libcindex_diag.so: $(CPP)/cindex.cpp
	$(CXX) -O3 -march=native -shared -fPIC -DFILT_DIAG -o $@ $< -lquadmath

clean:
	rm -f $(CPP)/libcindex.so $(CPP)/libwop.so $(CPP)/libcindex_v5_zcapge.so $(CPP)/libcindex_diag.so $(ENG)/_iast_engine_tkde.so
	rm -rf build

.PHONY: all diag clean
