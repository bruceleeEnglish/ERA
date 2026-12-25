#!/bin/bash
# Builds the benchmark and the tests in build/ and runs the tests.  The Faiss arms are included if .venv and
# third_party/faiss-1.15.0 exist, the SAQ and CAQ arms if scripts/setup/get_saq.sh has been run, the E8Q arm if
# scripts/setup/get_e8q.sh has been run.
#   bash scripts/setup/build.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release | grep -E "arm (en|dis)abled" || true
tests=(test_era)
if [ -d third_party/E8Q ]; then tests+=(test_e8q); fi
cmake --build build -j "${JOBS:-$(nproc)}" --target ann_interleaved "${tests[@]}"
for t in "${tests[@]}"; do "build/$t"; done
