#!/usr/bin/env bash
# Build fast_eb against the igraph C core vendored in the R igraph package the image's R uses,
# so its Girvan-Newman arithmetic is the same as R's cluster_edge_betweenness.
#
# Compiled for baseline x86-64 with -ffp-contract=off: no FMA, so every edge-betweenness sum
# rounds exactly as in igraph and ties break the same way.
#
# usage: build_fasteb.sh <R igraph source tarball> <fast_eb.c> <install dir>
set -euo pipefail
TARBALL=$(realpath "$1"); SRC=$(realpath "$2"); OUT=$3
WORK=$(mktemp -d)
cd "$WORK"
tar --no-same-owner -xzf "$TARBALL"
# the R package ships the vendored igraph version only in its header; cmake wants it in a file
sed -n 's/^#define IGRAPH_VERSION "\(.*\)"$/\1/p' igraph/src/vendor/igraph_version.h > igraph/src/vendor/cigraph/IGRAPH_VERSION
# and leaves out the doc, tests and examples directories that igraph's CMakeLists.txt adds
for d in doc tests examples; do mkdir -p igraph/src/vendor/cigraph/$d; touch igraph/src/vendor/cigraph/$d/CMakeLists.txt; done
cmake -S igraph/src/vendor/cigraph -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
    -DBUILD_TESTING=OFF -DIGRAPH_OPENMP_SUPPORT=OFF -DIGRAPH_GLPK_SUPPORT=ON -DIGRAPH_GRAPHML_SUPPORT=OFF \
    -DIGRAPH_USE_INTERNAL_BLAS=ON -DIGRAPH_USE_INTERNAL_LAPACK=ON -DIGRAPH_USE_INTERNAL_ARPACK=ON \
    -DIGRAPH_USE_INTERNAL_GLPK=ON -DIGRAPH_USE_INTERNAL_GMP=ON -DIGRAPH_USE_INTERNAL_PLFIT=ON \
    -DCMAKE_C_FLAGS="-march=x86-64 -mtune=generic" -DCMAKE_CXX_FLAGS="-march=x86-64 -mtune=generic"
cmake --build build --target igraph -j "$(nproc)"
mkdir -p "$OUT"
gcc -O2 -march=x86-64 -mtune=generic -ffp-contract=off -fopenmp \
    -Ibuild/include -Iigraph/src/vendor/cigraph/include \
    -o "$OUT/fast_eb" "$SRC" build/src/libigraph.a -lm -lstdc++
cd /; rm -rf "$WORK"
