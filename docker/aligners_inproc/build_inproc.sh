#!/usr/bin/env bash
# Build MAFFT's tbfast, dvtditr, disttbfast and dndpre as shared libraries plus the
# in-process harness (libmafftinproc.so), from the MAFFT source tree the aligners
# image is built from, with the patches in ./patches applied.
#
# Single-threaded build (no -Denablemultithread): MAFFT's thread-local caches become
# ordinary statics, which the harness resets between alignments. Results are
# identical to the multithreaded `mafft --auto --thread 2` the pipeline runs.
#
# usage: build_inproc.sh <mafft core dir> <patch dir> <harness .c> <install dir>
set -euo pipefail
SRC=$(realpath "$1"); PATCHES=$(realpath "$2"); HARNESS=$(realpath "$3"); OUT=$4
WORK=$(mktemp -d)
cp "$SRC"/*.c "$SRC"/*.h "$WORK/"
for p in "$PATCHES"/*.patch; do (cd "$WORK" && sed 's#core/##g' "$p" | patch -p1 -s); done

PERM="-Wno-error=implicit-function-declaration -Wno-error=incompatible-pointer-types -Wno-error=int-conversion -Wno-error=implicit-int -w"
CF="-std=c99 -fPIC -g -fno-omit-frame-pointer -O3 -Dexit=mafftlib_exit $PERM"
COMMON="mtxutl io mltaln9 tddis constants partSalignmm Lalignmm rna Salignmm Dalignmm Falign Falign_localhom Galign11 Lalign11 genalign11 MSalignmm SAalignmm defs fft fftFunctions addfunctions"
TB_ONLY="pairlocalalign MSalign11"
DV_ONLY="nj tditeration treeOperation"
DNDPRE_OBJS="dndpre io constants mtxutl mltaln9 defs Galign11 Lalign11 genalign11"

cd "$WORK"
for f in $COMMON $TB_ONLY $DV_ONLY; do gcc $CF -c $f.c -o $f.o & done; wait
for prog in tbfast dvtditr disttbfast dndpre; do
    gcc $CF -Dmain=${prog}_main -c $prog.c -o $prog.o
    echo "{ global: ${prog}_main; local: *; };" > $prog.map
done
LDF="-O3 -shared -Wl,-z,now -Wl,-z,norelro -Wl,-Bsymbolic"
mkdir -p "$OUT"
gcc $LDF -Wl,--version-script=tbfast.map -o "$OUT/libtbfast.so" tbfast.o $(for f in $COMMON $TB_ONLY; do echo $f.o; done) -lm -lpthread
gcc $LDF -Wl,--version-script=dvtditr.map -o "$OUT/libdvtditr.so" dvtditr.o $(for f in $COMMON $DV_ONLY; do echo $f.o; done) -lm -lpthread
gcc $LDF -Wl,--version-script=disttbfast.map -o "$OUT/libdisttbfast.so" disttbfast.o $(for f in $COMMON; do echo $f.o; done) -lm -lpthread
gcc $LDF -Wl,--version-script=dndpre.map -o "$OUT/libdndpre.so" $(for f in $DNDPRE_OBJS; do echo $f.o; done) -lm -lpthread
gcc -O3 -fPIC -g -fvisibility=hidden -shared -o "$OUT/libmafftinproc.so" "$HARNESS" -ldl
cd /; rm -rf "$WORK"
