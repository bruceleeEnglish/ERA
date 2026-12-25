#!/bin/bash
# The simulator against the engine (Exp-4), on the first 100 tuning queries, k = 10 and 100, nprobe 16, 64 and 256, for the four
# configurations of the ablation on the 1M datasets: the counters of the engine (one process per setting), the simulator
# (scripts/model/simulate_scan.py), and the comparison (scripts/model/compare_counters.py) -> 1m/simval/validate.txt
#   bash scripts/run/simulator.sh [<dataset>:<B> ...]
source "$(dirname "$0")/lib.sh"
if [ $# = 0 ]; then set -- gist1m:4 openai1536:3 msmarco1m:4 deep256:5; fi
D=$RESULTS/1m/simval; log=$D/prof/all.log
mkdir -p "$D/prof" "$D/sim"
if [ -n "$DRY" ]; then log=/dev/null; else : > "$log"; : > "$D/validate.txt"; fi
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16      # of the simulator
for e in "$@"; do
  dataset "${e%%:*}"; b=${e#*:}
  ours=$(selected OURSC)
  p=$(of "$PLANS" "$b"); c=$(of "$ours" "$b"); L=$(planes "$c"); M=$(sketch "$c")
  tag=L$L; if [ "$M" != 0 ]; then tag=L${L}ts$M; fi
  echo "== simulator $DS $tag"
  for k in 10 100; do
    for n in 16 64 256; do
      line=$(counters "$D/prof/${DS}_${tag}_k${k}_np$n" 0 100 "$k" "$n" "$(era_arm "$p" "$c")")
      echo "$DS $tag k=$k nprobe=$n | $line" | tee -a "$log"
    done
  done
  if [ -n "$DRY" ]; then continue; fi
  $PY scripts/model/simulate_scan.py --data "data/$DS" --pca "$PCA" --plan "$p" --lead-planes "$L" --sketch-bits "$M" --out "$D/sim/${DS}_$tag.json" \
      > "$D/sim/${DS}_$tag.log" 2>&1
  python3 scripts/model/compare_counters.py "$D/prof/all.log" "$DS" "$D/sim/${DS}_$tag.json" "$tag=era" | tee -a "$D/validate.txt"
done
