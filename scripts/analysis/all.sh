#!/bin/bash
# Every analysis from the result files: the checks, the summaries next to the result files, almost all numbers of the text, and
# docs/RESULTS.md with its figures.  On the shipped logs, all tables and numbers are identical to the files in the
# repository; the pixels of the figures depend on the installed fonts.
#   bash scripts/analysis/all.sh                              the logs -> docs/
#   RESULTS=runs bash scripts/analysis/all.sh runs/report     new runs -> runs/report/ (parts without runs are skipped)
set -euo pipefail
cd "$(dirname "$0")/../.."
export RESULTS=${RESULTS:-logs}
OUT=${1:-docs}
PY=${PY:-python3}      # needs numpy and matplotlib
A=scripts/analysis
has() { [ -d "$RESULTS/$1" ]; }
to() { local f=$1; shift; echo "$f"; "$@" > "$f.tmp"; mv "$f.tmp" "$f"; }

if has 1m || has scale || has 10m; then $PY scripts/model/layout.py --check "$RESULTS"; fi
$PY $A/check_selection.py
$PY $A/repeatability.py
if has variance; then to "$RESULTS/variance/table.md" $PY $A/variance_table.py; fi
if has 10m/rq/final || has 10m/ho/final; then
  if [ -f "$RESULTS/10m/prof_lines.txt" ]; then to "$RESULTS/10m/profile.md" $PY $A/profile_10m.py; fi
  to "$RESULTS/10m/summary.md" $PY $A/summary_10m.py
  to "$RESULTS/10m/summary_fastest_baselines.md" env BASELINE_RULE=fastest $PY $A/summary_10m.py
fi
if has scale; then to "$RESULTS/scale/summary.md" $PY $A/summary_scale.py; fi
if has 1m; then
  to "$RESULTS/1m/summary.md" $PY $A/summary_1m.py
  to "$RESULTS/1m/summary_fastest_baselines.md" env BASELINE_RULE=fastest $PY $A/summary_1m.py
  to "$RESULTS/1m/narrower_config_gain.md" $PY $A/narrower_config_gain.py
fi
if has e8q; then to "$RESULTS/e8q/summary.md" $PY $A/summary_e8q.py; fi
if has 1m/ladder && has 1m/simval && has 10m/rq/final && has 10m/rq/ladder && [ -f "$RESULTS/10m/profile.md" ] && has 10m/ho/final && has scale && has saqm && has e8q && has variance && has codes; then
  mkdir -p "$OUT"
  $PY $A/make_results.py "$OUT"
  to "$OUT/text_numbers.txt" $PY $A/text_numbers.py
fi
