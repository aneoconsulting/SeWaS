#!/bin/bash
# Cross-compile SeWaS (MPI + StarPU) for aarch64 (Raspberry Pi 5) inside a rootless
# podman container, and produce a self-contained bundle in build-aarch64/bundle:
#   bundle/bin/   sewas, kernel_bench, unit tests
#   bundle/lib/   runtime libs absent from a stock Ubuntu 24.04 node (StarPU, Boost, spdlog, fmt)
#   bundle/data/  input decks
# Usage: scripts/cross-aarch64/build.sh            (from the repo root, on the x86_64 host)
#        SEWAS_FXT=1 scripts/cross-aarch64/build.sh
#   SEWAS_FXT=1 builds a separate tracing variant in build-aarch64-fxt/ (tarball
#   sewas-aarch64-fxt.tar.gz): StarPU linked statically against FxT, plus starpu_fxt_tool
#   and the Paje helpers in bundle/bin to post-process the traces on a node. Tracing has a
#   cost: use that bundle for traces, the plain one for timings.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
IMAGE=sewas-cross-aarch64
STARPU_VERSION=1.4.7
STARPU_SHA256=1eb3df551089153fe6e0b172ad95118434b4a81ea9eaa5a2c38725d0db53b13e
FXT_VERSION=0.3.17
FXT_SHA256=165ff89c826149d01ed0f3a177c0f80e284a4f22f31bcbf3e7d263e7215e7f9a
SEWAS_FXT=${SEWAS_FXT:-0}
# The head node also runs the cluster's monitoring stack: a full -j$(nproc) build of the
# Eigen-heavy sources ran it out of memory (2026-12-17). Keep few jobs and cap the
# container so an OOM kills the build, not the services. Override with JOBS / BUILD_MEM.
JOBS=${JOBS:-3}
BUILD_MEM=${BUILD_MEM:-6g}

if [ "${1:-}" != "--in-container" ]; then
    podman build --platform linux/amd64 -t "$IMAGE" "$ROOT/scripts/cross-aarch64"
    exec podman run --platform linux/amd64 --rm --memory="$BUILD_MEM" \
        -e SEWAS_FXT="$SEWAS_FXT" -e JOBS="$JOBS" -v "$ROOT:/src:Z" -w /src "$IMAGE" \
        bash /src/scripts/cross-aarch64/build.sh --in-container
fi

SUFFIX=
[ "$SEWAS_FXT" = 1 ] && SUFFIX=-fxt
OUT=/src/build-aarch64$SUFFIX
PREFIX=$OUT/deps                     # StarPU (and FxT) install prefix (aarch64)
mkdir -p "$OUT"

# ---- FxT (tracing variant only; static + PIC so it ends up inside libstarpu) ---------
FXT_ARG=()
if [ "$SEWAS_FXT" = 1 ]; then
    if [ ! -f "$PREFIX/lib/libfxt.a" ]; then
        cd "$OUT"
        tarball=fxt-$FXT_VERSION.tar.gz
        [ -f "$tarball" ] || wget -q "https://download.savannah.gnu.org/releases/fkt/$tarball"
        echo "$FXT_SHA256  $tarball" | sha256sum -c -
        rm -rf fxt-src && mkdir fxt-src && tar xzf "$tarball" -C fxt-src --strip-components=1
        cd fxt-src
        ./configure --host=aarch64-linux-gnu --prefix="$PREFIX" --disable-shared --with-pic \
            CC=aarch64-linux-gnu-gcc
        make -j"$JOBS"
        make install
    fi
    FXT_ARG=(--with-fxt="$PREFIX")
fi

# ---- StarPU (autotools cross build) -----------------------------------------------
if [ ! -f "$PREFIX/lib/pkgconfig/starpumpi-1.4.pc" ]; then
    cd "$OUT"
    tarball=starpu-$STARPU_VERSION.tar.gz
    [ -f "$tarball" ] || wget -q "https://files.inria.fr/starpu/starpu-$STARPU_VERSION/$tarball"
    echo "$STARPU_SHA256  $tarball" | sha256sum -c -
    rm -rf starpu-src && mkdir starpu-src && tar xzf "$tarball" -C starpu-src --strip-components=1
    cd starpu-src
    # Same options as cmake/resources/starpu/CMakeLists.txt, plus cross-compilation settings.
    ./configure --host=aarch64-linux-gnu --prefix="$PREFIX" \
        CC=aarch64-linux-gnu-gcc CXX=aarch64-linux-gnu-g++ \
        PKG_CONFIG_LIBDIR=/usr/lib/aarch64-linux-gnu/pkgconfig:/usr/share/pkgconfig \
        --with-mpicc=/usr/local/bin/aarch64-linux-gnu-mpicc \
        --with-mpicxx=/usr/local/bin/aarch64-linux-gnu-mpicxx \
        --disable-mpi-check \
        --disable-build-tests --disable-build-examples --disable-build-doc \
        --disable-fortran --disable-cuda --disable-opencl \
        --enable-maxcpus=128 "${FXT_ARG[@]}" \
        "CFLAGS=-g -O2 -std=gnu17"
    make -j"$JOBS"
    make install
fi

# ---- SeWaS -----------------------------------------------------------------------
export PKG_CONFIG_LIBDIR=$PREFIX/lib/pkgconfig:/usr/lib/aarch64-linux-gnu/pkgconfig:/usr/share/pkgconfig
cmake -S /src -B "$OUT/build" \
    -DCMAKE_TOOLCHAIN_FILE=/src/scripts/cross-aarch64/toolchain-aarch64.cmake \
    -DCMAKE_BUILD_TYPE=Release \
    -DDOWNLOAD_MISSING_DEPS=OFF \
    -DSEWAS_ARCH_FLAGS="-mcpu=cortex-a76" \
    -DSEWAS_DISTRIBUTED=ON -DSEWAS_WITH_STARPU=ON \
    -DBUILD_TESTING=ON -DCOLLECT_STATS=ON -DVERBOSE=ON
cmake --build "$OUT/build" -j"$JOBS"

# ---- Bundle ----------------------------------------------------------------------
B=$OUT/bundle
rm -rf "$B" && mkdir -p "$B/bin" "$B/lib" "$B/data"
cp "$OUT/build/sewas" "$OUT/build/kernel_bench" "$B/bin/"
if [ "$SEWAS_FXT" = 1 ]; then
    cp "$PREFIX"/bin/starpu_fxt_tool "$B/bin/"
    cp "$PREFIX"/bin/starpu_paje_* "$PREFIX"/bin/starpu_fxt_stats "$B/bin/" 2>/dev/null || true
fi
cp "$OUT"/build/tests/*Test "$B/bin/"
cp /src/data/input/* "$B/data/"
cp -a "$PREFIX"/lib/libstarpu*.so* "$B/lib/"
for l in libboost_program_options.so.1.83.0 'libspdlog.so.1*' 'libfmt.so.9*'; do
    cp -a /usr/lib/aarch64-linux-gnu/$l "$B/lib/"
done
for f in "$B"/bin/* "$B"/lib/*.so.*.*; do
    [ -L "$f" ] && continue
    file -b "$f" | grep -q '^ELF' || continue
    patchelf --set-rpath '$ORIGIN/../lib:$ORIGIN' "$f"
done
file "$B/bin/sewas"
tar czf "$OUT/sewas-aarch64$SUFFIX.tar.gz" -C "$OUT" bundle
echo "Bundle ready: build-aarch64$SUFFIX/sewas-aarch64$SUFFIX.tar.gz"
