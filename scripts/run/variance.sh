#!/bin/bash
# The first pass without the engine: its variance against the bits it reads (Exp-1, Exp-2, Table 4, Figure 3) for the segment
# plans of the paper, and the variance and calibration of the three sketch codes (Exp-3, Figure 4).  numpy only, no timing,
# but many cores: do not run it next to a timing run.
#   bash scripts/run/variance.sh [gist openai deep256 msmarco1m msmarco1m_b23 msmarco10m codes]      default: all
source "$(dirname "$0")/lib.sh"
if [ $# = 0 ]; then set -- deep256 gist msmarco1m msmarco1m_b23 openai msmarco10m codes; fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-16} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-16}

variance() {      # variance <output name> <dataset> <budgets, or all>
  local out=$RESULTS/variance/$1 b plans=()
  dataset "$2"
  for b in $([ "$3" = all ] && budgets || echo "$3"); do plans+=("$(of "$PLANS" "$b")"); done
  if grep -qs written "$out.log"; then echo "  $1: done before"; return 0; fi
  echo "  variance $1: ${plans[*]}"
  if [ -n "$DRY" ]; then return 0; fi
  mkdir -p "$RESULTS/variance"
  $PY scripts/model/measure_variance.py --data "data/$DS" --saq "$SAQ/$SAQ_NAME" --plan "${plans[@]}" --out "$out.json" > "$out.log" 2>&1
}
codes() {         # codes <dataset> <B> <tail: first dimension:dimensions> <sketch sizes>
  dataset "$1"
  echo "  codes $1 B$2"
  if [ -n "$DRY" ]; then return 0; fi
  mkdir -p "$RESULTS/codes"
  $PY scripts/model/verify_sketch_codes.py --data "data/$DS" --pca "$PCA" --tail "$3" --bits "$4" > "$RESULTS/codes/${DS}_b$2.txt"
}
for w in "$@"; do
  case $w in
    gist) variance gist gist1m all ;;
    openai) variance openai openai1536 "2 3 4" ;;
    deep256) variance deep256 deep256 all ;;
    msmarco1m) variance msmarco1m msmarco1m "4 5" ;;
    msmarco1m_b23) variance msmarco1m_b23 msmarco1m "2 3" ;;
    msmarco10m) variance msmarco10m msmarco10m_rq all ;;
    codes) codes gist1m 4 64:768 64,96,128,192; codes openai1536 4 192:1344 128,192,256; codes deep256 4 64:192 32,48,64,96 ;;
    *) echo "unknown $w" >&2; exit 1 ;;
  esac
done
if [ -z "$DRY" ] && [ -d "$RESULTS/variance" ]; then RESULTS=$RESULTS python3 scripts/analysis/variance_table.py > "$RESULTS/variance/table.md"; fi
