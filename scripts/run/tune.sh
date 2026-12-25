#!/bin/bash
# Selects the free parameters of SAQ and of ERA for every memory budget of a dataset, on the tuning queries 0-499.
#   1  the size of the sketch from the data alone (scripts/model/design_rule.py)
#   2  the configurations of ERA within SAQ's memory (scripts/model/sketch_candidates.py)
#   3  SAQ with its multiplier m = 2, 3, 4, 6, 8, 12, one process per budget                         -> tuneA
#   4  ERA with every candidate, one process per budget (a single candidate is not timed)            -> tuneB
#   5  the choice, by one rule for both methods (scripts/analysis/select_params.py); where it is m = 12, the edge of
#      SAQ's grid, m = 16 and 24 are added (tuneAedge) and the choice is repeated
# The last line of <output>/selection.txt holds the result; the other scripts read it from there.
#   bash scripts/run/tune.sh <dataset> [...]                                  datasets and settings: scripts/run/lib.sh
source "$(dirname "$0")/lib.sh"

saq_arms() { local b=$1 m a=(); shift; for m in "$@"; do a+=("saq_b${b}_m$m=saq:$b:m$m"); done; join "${a[@]}"; }

choose() {      # over all tuning runs so far -> selection.txt
  local b m c s saqm="" ours="" dirs t k
  : > "$OUT/selection.txt"
  for b in $(budgets); do
    dirs=()
    for t in tuneA tuneAedge tuneB; do for k in 10 100; do if [ -d "$OUT/$t/${DS}_k${k}_p$b" ]; then dirs+=("$OUT/$t/${DS}_k${k}_p$b"); fi; done; done
    s=$($PY scripts/analysis/select_params.py --budget-bytes "$BYTES" --tol 0 --ceiling 0.005 --z 2.5 "${dirs[@]}")
    echo "$s" | tee -a "$OUT/selection.txt"
    m=$(echo "$s" | awk -v b="B$b:" '$1 == "saq" && $2 == b && $3 == "choose" {print substr($4, 2)}')
    c=$(echo "$s" | awk -v b="B$b:" '$1 == "ours" && $2 == b && $3 == "choose" {print $4}')
    if [ -z "$c" ]; then c=$(candidates "$b"); fi      # the only candidate
    saqm="$saqm${saqm:+ }$b:$m"; ours="$ours${ours:+ }$b:$c"
  done
  echo "SAQM=\"$saqm\" OURSC=\"$ours\" BUDGET=\"$BYTES\"" | tee -a "$OUT/selection.txt"
}
candidates() { awk -v b="$1" '$1 == b {gsub(/,/, " ", $2); print $2}' "$OUT/candidates.txt"; }

for ds in "$@"; do
  dataset "$ds"
  echo "== tuning $DS"
  mkdir -p "$OUT" "$(dirname "$RULE")"
  if [ "$DS" = deep10m ]; then
    printf '%s\n' "2 p2 52" "3 i4,p3 68" "4 i5,p4 84" "5 i6,p5 100" > "$OUT/candidates.txt"      # the widest codes that fit
  else
    if [ ! -s "$RULE" ]; then
      $PY scripts/model/design_rule.py --data "data/$DS" --saq "$SAQ/$SAQ_NAME" --plan $(for e in $PLANS; do echo "${e#*:}"; done) > "$RULE.tmp"
      mv "$RULE.tmp" "$RULE"
    fi
    python3 scripts/model/sketch_candidates.py --rule "$RULE" --plans "$PLANS" --budgets "$BYTES" | tee "$OUT/candidates.txt"
  fi
  for b in $(budgets); do
    bench "$OUT/tuneA/${DS}_k{k}_p$b" saq 0 500 "$TUNE_TRIALS" "$(saq_arms "$b" 2 3 4 6 8 12)"
  done
  for b in $(budgets); do
    a=()
    for c in $(candidates "$b"); do a+=("ours_b${b}_$c=$(era_arm "$(of "$PLANS" "$b")" "$c")"); done
    if [ ${#a[@]} -gt 1 ]; then bench "$OUT/tuneB/${DS}_k{k}_p$b" ours 0 500 "$TUNE_TRIALS" "$(join "${a[@]}")"; fi
  done
  if [ -z "$DRY" ]; then choose; fi
  edge=0; chosen=$(selected SAQM)
  for b in $(budgets); do
    if [ "$(of "$chosen" "$b")" -ge 12 ]; then bench "$OUT/tuneAedge/${DS}_k{k}_p$b" saq 0 500 "$TUNE_TRIALS" "$(saq_arms "$b" 16 24)"; edge=1; fi
  done
  if [ $edge = 1 ] && [ -z "$DRY" ]; then choose; fi
done
