#!/bin/bash
# The run scripts against the logs: with the logged design rules and selections, a dry run of every experiment must write the
# same arms as the logged runs did (compare_arms.py brings the short and the long spelling of an arm to one form).
# Needs no data, no build and no Linux.   usage: bash tests/test_run_scripts.sh
set -euo pipefail
cd "$(dirname "$0")/.."
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
(cd logs && find . \( -name design_rule.txt -o -path './1m/design_rule/*' -o -name 'selection*.txt' \) -print0 | while IFS= read -r -d '' f; do
  mkdir -p "$T/$(dirname "$f")"; cp "$f" "$T/$f"; done)
mv "$T/10m/ho/selection_edge.txt" "$T/10m/ho/selection.txt"      # the selection after SAQ's grid was extended
DRY=1 RESULTS=$T bash scripts/run/all.sh > "$T/out.txt" || { tail -5 "$T/out.txt"; exit 1; }
python3 tests/compare_arms.py logs "$T"
