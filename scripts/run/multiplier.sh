#!/bin/bash
# SAQ with every multiplier of its grid against the selected configuration of ERA (Exp-13, Table 8): all arms in one process per
# dataset, on the report queries, at budget B4 (OpenAI-1536: B3, because its B4 configuration of ERA has nothing to tune).
#   bash scripts/run/multiplier.sh [dataset ...]             default: every dataset but DEEP-96, whose code ERA stores differently
source "$(dirname "$0")/lib.sh"
if [ $# = 0 ]; then set -- deep256 gist1m openai1536 msmarco1m $PREFIXES $LARGE; fi

for ds in "$@"; do
  dataset "$ds"
  b=4; if [ "$DS" = openai1536 ]; then b=3; fi
  echo "== multiplier $DS B$b"
  ours=$(selected OURSC)
  a=("ours_b$b=$(era_arm "$(of "$PLANS" "$b")" "$(of "$ours" "$b")")")      # built first: its build needs the most memory
  for m in 2 3 4 6 8 12; do a+=("saq_b${b}_m$m=saq:$b:m$m"); done
  bench "$RESULTS/saqm/$MULTIPLIER/${DS}_k{k}" all "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")"
done
