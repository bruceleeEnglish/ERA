#!/bin/bash
# E8Q (official code) against ERA in the setting of the paper (Exp-9 to Exp-12), on the report queries.
#   setting   codes, factors and ids in memory and no raw vectors, as for every method: E8Q's own search without re-ranking
#   memory    one configuration, its widest code: one bit per dimension, which is below every budget
#   tables    the length of E8Q's lookup tables (16, 32 or 64 entries, the same codes) is chosen on the tuning queries
#             (scripts/analysis/select_e8q.py); the larger MSMARCO sets take the choice of MSMARCO-1M
#   arms      in one process: E8Q, ERA as selected by tune.sh, at every budget on the 1M datasets and DEEP-96 and at B2 on the
#             larger MSMARCO sets, and on the former also RaBitQ-Library at one bit per dimension
#   check     on the 1M datasets and DEEP-96, build/test_e8q first compares the arm with E8Q's own index of the dataset
#   bash scripts/run/e8q.sh <dataset> [...]                                   one query thread; datasets: scripts/run/lib.sh
#   THREADS=16 bash scripts/run/e8q.sh msmarco10m_rq msmarco10m               16 query threads, as in report.sh
source "$(dirname "$0")/lib.sh"
THREADS=${THREADS:-1}
if [ -z "$DRY" ] && [ ! -x "$BUILD/test_e8q" ]; then
  echo "the E8Q arm is not built: run scripts/setup/get_e8q.sh and scripts/setup/build.sh first" >&2; exit 1
fi

for ds in "$@"; do
  dataset "$ds"
  echo "== E8Q $DS, $THREADS query thread(s)"
  out=$RESULTS/e8q/$DS; choice=$RESULTS/e8q/msmarco1m/selection.txt; ours=$(selected OURSC); on=2; flags=
  if [ "$GROUP" = 1m ]; then
    if [ "$THREADS" != 1 ]; then echo "the runs with several query threads are for MSMARCO-10M" >&2; exit 1; fi
    choice=$out/selection.txt; on=$(budgets)
    mkdir -p "$out"
    if [ -z "$DRY" ] && ! grep -qs "^ALL TESTS PASSED" "$out/test_e8q.log"; then "$BUILD/test_e8q" "data/$DS" > "$out/test_e8q.log"; fi
    bench "$out/tune/${DS}_k{k}" e8q 0 500 "$TUNE_TRIALS" "e8q_b1_e16=e8q:8:e16,e8q_b1_e32=e8q:8:e32,e8q_b1_e64=e8q:8:e64"
    if [ -z "$DRY" ]; then $PY scripts/analysis/select_e8q.py "$out/tune/${DS}_k10" "$out/tune/${DS}_k100" | tee "$choice"; fi
  fi
  if [ ! -s "$choice" ]; then echo "no choice of E8Q's tables: run scripts/run/e8q.sh msmarco1m first" >&2; exit 1; fi
  if [ "$THREADS" != 1 ]; then flags=8h; fi                                                  # no prefetching with many threads
  a=("e8q_b1=e8q:8:$(awk '$1 == "choose" {print $2}' "$choice")")
  for b in $on; do a+=("ours_b$b=$(era_arm "$(of "$PLANS" "$b")" "$(of "$ours" "$b")" $flags)"); done
  if [ "$GROUP" = 1m ]; then a+=(lib_1bit=lib:1); fi
  if [ "$THREADS" = 1 ]; then
    bench "$out/final/${DS}_k{k}" e8q "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")"
  else
    bench "$out/final/${DS}_mt${THREADS}_k{k}" e8q "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")" \
          --search-cpus "$([ -n "$DRY" ] || query_cpus "$THREADS")" --batch 32
  fi
done
