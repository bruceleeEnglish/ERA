#!/bin/bash
# Optional: E8Q (the official code, version 1.0.0, commit 489d6a8, unmodified) into third_party/E8Q.  Every file is compared with
# the tree of that commit (E8Q.489d6a8.tree.txt, the output of "git ls-tree -r"), so a modified or incomplete copy is an error.
# Run it before scripts/setup/build.sh, which then includes the E8Q arm and its test.
#   bash scripts/setup/get_e8q.sh
set -euo pipefail
cd "$(dirname "$0")/../../third_party"
PIN=489d6a864831b7a3b7607b65f99d40de2da27bb5
if [ ! -d E8Q ]; then
  echo "downloading LuShuhang/E8Q $PIN"
  rm -rf E8Q.tmp; mkdir E8Q.tmp
  curl -q -sS -L --fail --retry 5 -o E8Q.tar.gz "https://codeload.github.com/LuShuhang/E8Q/tar.gz/$PIN"
  tar -xzf E8Q.tar.gz -C E8Q.tmp --strip-components=1
  rm -f E8Q.tar.gz; mv E8Q.tmp E8Q
fi
bad=0; n=0
while IFS=$'\t' read -r meta path; do
  n=$((n + 1))
  if [ ! -f "E8Q/$path" ] || [ "$(git hash-object --no-filters "E8Q/$path")" != "${meta##* }" ]; then
    bad=$((bad + 1)); echo "  differs: $path" >&2
  fi
done < E8Q.489d6a8.tree.txt
echo "E8Q $PIN: $n files, $bad modified"
[ "$bad" = 0 ]
