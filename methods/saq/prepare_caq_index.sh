#!/bin/bash
# The CAQ indexes (the code of SAQ's paper without dimension segmentation), built by SAQ's own create_index on the files of
# prepare_saq_data.sh.   bash methods/saq/prepare_caq_index.sh <SAQ's name of the dataset> "<B list>"
set -euo pipefail
cd "$(dirname "$0")/../../third_party/SAQ"
NAME=$1; BITS=$2
for B in $BITS; do
  if [ -f "data/$NAME/ivf4096_b${B}_caq_adj_pca.index" ]; then continue; fi
  ./bin/create_index -dataset "$NAME" -B "$B" -K 4096 -enable_segmentation=false > "data/$NAME/create_caq_b$B.log" 2>&1 \
    || echo "create_index (CAQ) B=$B FAILED (exit $?)" | tee -a "data/$NAME/create_caq_b$B.log"
  grep -E "index saved|Indexing time" "data/$NAME/create_caq_b$B.log" | sed 's/.*ivf.hpp:[0-9]*\] //' || true
done
