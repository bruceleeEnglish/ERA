#!/bin/bash
# A prepared dataset in SAQ's file layout (links: the same centroids and labels as every other method), SAQ's own PCA script, and
# SAQ's own index builder with dimension segmentation, for a list of budgets.
#   bash methods/saq/prepare_saq_data.sh <dataset> <SAQ's name of it> "<B list>"
#   PCA_STREAM=1   methods/saq/pca_stream.py instead of SAQ's pca.py: the same computation in chunks, for 10M vectors
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT=$(pwd); DS=$1; NAME=$2; BITS=$3
D=third_party/SAQ/data/$NAME
mkdir -p "$D" third_party/SAQ/results/saq
link() { if [ ! -f "$D/$2" ] || [ -L "$D/$2" ]; then ln -sfn "$ROOT/data/$DS/$1" "$D/$2"; fi; }      # keeps a padded copy (pad_for_saq.py)
link base.fvecs "${NAME}_base.fvecs"
link query.fvecs "${NAME}_query.fvecs"
link gt.ivecs "${NAME}_groundtruth.ivecs"
link centroids.fvecs "${NAME}_centroid_4096.fvecs"
link labels.ivecs "${NAME}_cluster_id_4096.ivecs"
cd third_party/SAQ
if [ ! -f "data/$NAME/pca.done" ]; then
  script=python/pca.py; if [ -n "${PCA_STREAM:-}" ]; then script=$ROOT/methods/saq/pca_stream.py; fi
  PYTHONPATH=python "$ROOT/.venv/bin/python" "$script" "$NAME" 2>&1 | tail -3
  touch "data/$NAME/pca.done"
fi
for B in $BITS; do
  if [ -f "data/$NAME/ivf4096_b${B}_caq_adj_seg_pca.index" ]; then continue; fi
  ./bin/create_index -dataset "$NAME" -B "$B" -K 4096 > "data/$NAME/create_index_b$B.log" 2>&1 || echo "create_index B=$B FAILED (exit $?)" | tee -a "data/$NAME/create_index_b$B.log"
  grep -E "bits: \||index saved|Indexing time" "data/$NAME/create_index_b$B.log" | sed 's/.*ivf.hpp:[0-9]*\] //' || true
done
