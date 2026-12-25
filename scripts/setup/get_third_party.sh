#!/bin/bash
# Puts unmodified copies of the libraries into third_party/:
#   RaBitQ-Library   commit 9121a79; every file is compared with the tree of that commit (RaBitQ-Library.9121a79.tree.txt, the
#                    output of "git ls-tree -r"), so a modified or incomplete copy is an error
#   faiss-1.15.0     the headers for the library of the faiss-cpu package
# The source archives come from codeload.github.com.   usage: bash scripts/setup/get_third_party.sh
set -euo pipefail
cd "$(dirname "$0")/../../third_party"
PIN=9121a79ae0f5e23d3c5f5aef2431e872b89afd92
fetch() {      # fetch <repository> <commit or tag> <folder>
  if [ -d "$3" ]; then echo "$3: already there"; return 0; fi
  echo "downloading $1 $2"
  rm -rf "$3.tmp"; mkdir "$3.tmp"
  curl -q -sS -L --fail --retry 5 -o "$3.tar.gz" "https://codeload.github.com/$1/tar.gz/$2"
  tar -xzf "$3.tar.gz" -C "$3.tmp" --strip-components=1
  rm -f "$3.tar.gz"; mv "$3.tmp" "$3"
}
fetch VectorDB-NTU/RaBitQ-Library "$PIN" RaBitQ-Library
bad=0; n=0
while IFS=$'\t' read -r meta path; do
  n=$((n + 1))
  if [ ! -f "RaBitQ-Library/$path" ] || [ "$(git hash-object --no-filters "RaBitQ-Library/$path")" != "${meta##* }" ]; then
    bad=$((bad + 1)); echo "  differs: $path" >&2
  fi
done < RaBitQ-Library.9121a79.tree.txt
echo "RaBitQ-Library $PIN: $n files, $bad modified"
[ "$bad" = 0 ]
fetch facebookresearch/faiss refs/tags/v1.15.0 faiss-1.15.0
