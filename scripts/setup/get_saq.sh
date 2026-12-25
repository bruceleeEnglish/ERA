#!/bin/bash
# Optional: SAQ (the official code, commit 2163ebc, unmodified) and the three libraries it needs, into third_party/, and their
# build (methods/saq/build_saq.sh).  Run it before scripts/setup/build.sh, which then includes the SAQ and CAQ arms.
#   bash scripts/setup/get_saq.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
PIN=2163ebcedd0ad9c9f4de326e6ca7a860f9eafe52
get() { if [ ! -s "$2" ]; then echo "downloading $1"; curl -q -sS -L --fail --retry 5 -o "$2.part" "$1"; mv "$2.part" "$2"; fi; }
if [ ! -d third_party/SAQ ]; then
  get "https://codeload.github.com/howarlii/SAQ/tar.gz/$PIN" third_party/saq.tar.gz
  rm -rf third_party/SAQ.tmp; mkdir third_party/SAQ.tmp
  tar -xzf third_party/saq.tar.gz -C third_party/SAQ.tmp --strip-components=1
  rm -f third_party/saq.tar.gz; mv third_party/SAQ.tmp third_party/SAQ
fi
D=third_party/saq_deps
mkdir -p $D
get https://codeload.github.com/fmtlib/fmt/tar.gz/refs/tags/10.2.1 $D/fmt-10.2.1.tar.gz
get https://codeload.github.com/gflags/gflags/tar.gz/refs/tags/v2.2.2 $D/gflags-2.2.2.tar.gz
get https://codeload.github.com/google/glog/tar.gz/refs/tags/v0.6.0 $D/glog-0.6.0.tar.gz
bash methods/saq/build_saq.sh
