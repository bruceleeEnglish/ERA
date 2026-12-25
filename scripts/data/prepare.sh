#!/bin/bash
# Prepares datasets end to end: the files that every method reads (data/<name>/), SAQ's PCA files, which ERA uses as well, and the
# indexes of SAQ and CAQ, whose segment plans ERA uses.  Needs scripts/setup/{setup_env,get_saq}.sh; docs/DATASETS.md has the
# sources, sizes and checksums.  A finished step is not repeated.
#   bash scripts/data/prepare.sh <dataset> [...]
#     gist1m openai1536 deep256 msmarco1m deep10m              deep10m is DEEP-96
#     msmarco10m                                               with its TREC queries, msmarco10m_rq
#     msmarco1250k_rq msmarco2500k_rq msmarco5m_rq             prefixes of msmarco10m, after it
# SAQ's create_index fails on GIST1M at B = 3 (a segment with one bit); the scripts go on without this index.
source "$(dirname "$0")/../run/lib.sh"
if [ ! -x third_party/SAQ/bin/create_index ]; then echo "SAQ is not built: run scripts/setup/get_saq.sh first" >&2; exit 1; fi

saq_files() {      # saq_files <budgets>: PCA, SAQ's indexes, CAQ's indexes, the check of plans and bytes
  bash methods/saq/prepare_saq_data.sh "$DS" "$SAQ_NAME" "$1"
  bash methods/saq/prepare_caq_index.sh "$SAQ_NAME" "$1"
  if [ "$DS" = deep10m ]; then $PY scripts/data/saq_layout.py "$SAQ" --bytes "$BYTES"
  else $PY scripts/data/saq_layout.py "$SAQ" --plans "$PLANS" --bytes "$BYTES"; fi
}
for ds in "$@"; do
  if [ "$ds" = msmarco10m_rq ]; then ds=msmarco10m; fi
  dataset "$ds"
  echo "== $DS"
  case $DS in
    msmarco10m)
      bash scripts/data/download_msmarco10m.sh
      $PY scripts/data/prepare_msmarco10m.py
      PCA_STREAM=1 saq_files "2 3 4 5"
      $PY scripts/data/link_real_queries.py ;;
    msmarco1250k_rq) $PY scripts/data/prepare_msmarco10m.py --prefix 1250k:1250000; PCA_STREAM=1 saq_files "2 3 4 5" ;;
    msmarco2500k_rq) $PY scripts/data/prepare_msmarco10m.py --prefix 2500k:2500000; PCA_STREAM=1 saq_files "2 3 4 5" ;;
    msmarco5m_rq) $PY scripts/data/prepare_msmarco10m.py --prefix 5m:5000000; PCA_STREAM=1 saq_files "2 3 4 5" ;;
    deep10m)
      $PY scripts/data/prepare_datasets.py deep10m
      if [ ! -f "${PCA}_pca_matrix.fvecs" ]; then $PY scripts/data/make_pca.py data/deep10m "$PCA"; fi
      if [ ! -L "$SAQ/${SAQ_NAME}_cluster_id_4096.ivecs" ]; then $PY scripts/data/pad_for_saq.py data/deep10m $SAQ_DATA "$SAQ_NAME"; fi
      saq_files "2 3 4 5" ;;
    deep256) $PY scripts/data/prepare_datasets.py deep256; saq_files "2 3 4 5 6" ;;
    *) $PY scripts/data/prepare_datasets.py "$DS"; saq_files "2 3 4 5" ;;
  esac
done
