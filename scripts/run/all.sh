#!/bin/bash
# All experiments of the paper, one process after the other, on an idle machine.  Prepare the data first (docs/DATASETS.md).
#   bash scripts/run/all.sh [small] [large] [prefixes] [model]            default: all four, in this order (large and prefixes need small)
#   small      the 1M datasets and DEEP-96: tuning, report, E8Q, ablation, SAQ's multiplier, simulator  Exp-4, 5, 6, 12, 13, 14, 15
#   large      MSMARCO-10M, TREC queries and held-out passages: the same, 16 query threads, profile   Exp-5, 7, 8, 9, 10, 11, 13, 14, 15
#   prefixes   the first 1.25M, 2.5M and 5M vectors of MSMARCO-10M                                    Exp-10, 13, 15
#   model      variance of the first pass and the sketch codes, without the engine                    Exp-1, 2, 3
# Results: $RESULTS (default runs/).  Tables and figures: RESULTS=runs python3 scripts/analysis/make_results.py runs/report
source "$(dirname "$0")/lib.sh"
export RESULTS BUILD NODE BASE_NODE BUILD_THREADS DRY PY
run() { bash "scripts/run/$1.sh" "${@:2}"; }
if [ $# = 0 ]; then set -- small large prefixes model; fi
for part in "$@"; do
  case $part in
    small)
      for d in $SMALL; do run tune "$d"; run report "$d"; done
      run e8q $SMALL
      run ablation gist1m:4 openai1536:3 msmarco1m:4 deep256:5
      run multiplier deep256 gist1m openai1536 msmarco1m
      run simulator ;;
    large)
      for d in $LARGE; do run tune "$d"; run report "$d"; THREADS=16 run report "$d"; done
      run e8q $LARGE; THREADS=16 run e8q $LARGE
      run ablation msmarco10m_rq:4 msmarco10m_rq:2 msmarco10m_rq:3 msmarco10m_rq:5
      run profile
      run multiplier $LARGE ;;
    prefixes)
      for d in $PREFIXES; do run tune "$d"; run report "$d"; done
      run e8q $PREFIXES
      run multiplier $PREFIXES ;;
    model) run variance ;;
    *) echo "unknown part $part" >&2; exit 1 ;;
  esac
done
