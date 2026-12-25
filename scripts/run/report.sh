#!/bin/bash
# The main comparison (Exp-9 to Exp-12): all methods on the report queries, with the configurations selected by tune.sh.
#   the 1M datasets and DEEP-96   one process with every method and budget; also ERA without its sketch (ablsk) and the base variant
#   MSMARCO-10M and its prefixes  one process per budget, because at 10M the indexes of all budgets do not fit one NUMA node
#   bash scripts/run/report.sh <dataset> [...]                                one query thread
#   THREADS=16 bash scripts/run/report.sh msmarco10m_rq msmarco10m            16 query threads, one per physical core (the node needs 18), batches of 32 queries
source "$(dirname "$0")/lib.sh"
THREADS=${THREADS:-1}

for ds in "$@"; do
  dataset "$ds"
  echo "== report $DS, $THREADS query thread(s)"
  saqm=$(selected SAQM); ours=$(selected OURSC)
  if [ "$GROUP" = 1m ]; then
    if [ "$THREADS" != 1 ]; then echo "the runs with several query threads are for MSMARCO-10M" >&2; exit 1; fi
    a=()
    for b in $LIB; do a+=("lib_${b}bit=lib:$b"); done
    for b in $(budgets); do a+=("saq_b$b=saq:$b:m$(of "$saqm" "$b")"); done
    for b in $CAQ; do a+=("caq_b$b=saq:$b:caq"); done
    a+=(pqfs_b2=faiss_pqfs:2 pqfs_b4=faiss_pqfs:4 opqfs_b2=faiss_opqfs:2 opqfs_b4=faiss_opqfs:4 lvq_4bit=lvq:4 lvq_8bit=lvq:8)
    for b in $(budgets); do
      p=$(of "$PLANS" "$b"); c=$(of "$ours" "$b")
      a+=("ours_b$b=$(era_arm "$p" "$c")")
      if [ "$DS" = deep10m ]; then continue; fi
      if [ "$(sketch "$c")" != 0 ]; then a+=("ablsk_b$b=era:$p:$(planes "$c"):0"); fi
      a+=("base_b$b=base:$p")
    done
    bench "$OUT/final/${DS}_k{k}" all "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")"
    continue
  fi
  for b in $(budgets); do
    p=$(of "$PLANS" "$b"); c=$(of "$ours" "$b"); m=$(of "$saqm" "$b")
    if [ "$THREADS" = 1 ]; then
      a=("ours_b$b=$(era_arm "$p" "$c")")
      if [ "$DS" = msmarco10m ]; then a+=("oursn_b$b=$(era_arm "$p" "$c" csr8hn)"); fi      # query PCA not timed, as in SAQ's paper
      if [ "$GROUP" = scale ]; then a+=("base_b$b=base:$p"); fi
      a+=("saq_b$b=saq:$b:m$m")
      if [ "$DS" = msmarco10m ]; then a+=("saqn_b$b=saq:$b:nopca:m$m"); fi
    else
      a=("ours_b$b=$(era_arm "$p" "$c" 8h)" "saq_b$b=saq:$b:m$m")                            # no prefetching with many threads
    fi
    a+=("caq_b$b=saq:$b:caq" "lib_${b}bit=lib:$b")
    if [ "$GROUP" = 10m ] && [ "$b" = 2 ]; then a+=(lib_7bit=lib:7); fi
    if [ "$THREADS" = 1 ]; then
      bench "$OUT/final/${DS}_k{k}" "b$b" "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")"
    else
      bench "$OUT/final/${DS}_mt${THREADS}_k{k}" "b$b" "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")" \
            --search-cpus "$([ -n "$DRY" ] || query_cpus "$THREADS")" --batch 32
    fi
  done
done
