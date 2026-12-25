#!/bin/bash
# Builds the official SAQ code (github.com/howarlii/SAQ, commit 2163ebc, unmodified) and its C++ dependencies inside
# third_party/; nothing is installed on the system.  Called by scripts/setup/get_saq.sh, which fetches the sources.
#   input   third_party/saq_deps/{gflags-2.2.2,glog-0.6.0,fmt-10.2.1}.tar.gz (checked against SHA256SUMS), third_party/SAQ/
#   output  third_party/saq_prefix/ (gflags, glog, fmt), third_party/SAQ/bin/{create_index, ...}
set -euo pipefail
cd "$(dirname "$0")/../.."
TP=$(pwd)/third_party
PREFIX=$TP/saq_prefix
J=${J:-16}
export CMAKE_POLICY_VERSION_MINIMUM=3.5      # CMake 4 refuses gflags 2.2.2, which asks for CMake 3.0.2
mkdir -p "$PREFIX" "$TP/saq_deps/build"
(cd "$TP/saq_deps" && sha256sum -c SHA256SUMS)
cd "$TP/saq_deps/build"
for t in gflags-2.2.2 glog-0.6.0 fmt-10.2.1; do [ -d $t ] || tar xzf ../$t.tar.gz; done
cmake -S gflags-2.2.2 -B gflags-b -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" -DBUILD_SHARED_LIBS=ON \
      -DBUILD_TESTING=OFF > gflags.log; cmake --build gflags-b -j $J >> gflags.log; cmake --install gflags-b >> gflags.log
cmake -S glog-0.6.0 -B glog-b -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" -DCMAKE_PREFIX_PATH="$PREFIX" \
      -DBUILD_SHARED_LIBS=ON -DWITH_GFLAGS=ON -DWITH_GTEST=OFF -DWITH_UNWIND=OFF -DBUILD_TESTING=OFF > glog.log
cmake --build glog-b -j $J >> glog.log; cmake --install glog-b >> glog.log
cmake -S fmt-10.2.1 -B fmt-b -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PREFIX" -DBUILD_SHARED_LIBS=ON \
      -DFMT_DOC=OFF -DFMT_TEST=OFF > fmt.log; cmake --build fmt-b -j $J >> fmt.log; cmake --install fmt-b >> fmt.log
# SAQ itself, with its own recommended flags (Release => -Ofast; CMakeLists adds -march=native and AVX-512)
cd "$TP/SAQ"
mkdir -p bin
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_UNIT_TESTS=OFF -DCMAKE_PREFIX_PATH="$PREFIX" \
      -DCMAKE_INSTALL_RPATH="$PREFIX/lib" -DCMAKE_BUILD_RPATH="$PREFIX/lib" > build.log
cmake --build build -j $J >> build.log
ls -la bin
