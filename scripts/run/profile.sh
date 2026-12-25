#!/bin/bash
# Scan statistics on MSMARCO-10M with TREC queries (Exp-8, Table 5): the blocks abandoned at every stage, the refined vectors and
# the cycles of every part of a query, for ERA (era) and the base variant (uni), at k = 10 and nprobe 384 (B4 also at 64).
# Counting cycles costs time itself, so the QPS of these runs is never used.
#   bash scripts/run/profile.sh
source "$(dirname "$0")/lib.sh"
dataset msmarco10m_rq
ours=$(selected OURSC)
lines=$RESULTS/10m/prof_lines.txt; if [ -n "$DRY" ]; then lines=/dev/null; fi
mkdir -p "$RESULTS/10m"; : > "$lines"
for b in $(budgets); do
  p=$(of "$PLANS" "$b"); c=$(of "$ours" "$b"); np=384
  if [ "$b" = 4 ]; then np="384 64"; fi
  for n in $np; do
    for arm in "era $(era_arm "$p" "$c")" "uni base:$p"; do
      line=$(counters "$OUT/prof/b${b}_${arm%% *}_np$n" "$FIRST" "$COUNT" 10 "$n" "${arm#* }")
      echo "$(date +%T) b${b}_${arm%% *} nprobe=$n | $line" | tee -a "$lines"
    done
  done
done
if [ -z "$DRY" ]; then RESULTS=$RESULTS python3 scripts/analysis/profile_10m.py > "$RESULTS/10m/profile.md"; fi
