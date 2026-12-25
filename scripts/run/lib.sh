#!/bin/bash
# Shared by the scripts of this folder, which source it: settings, the table of datasets, and the call of the benchmark.
#
# Settings (environment):
#   BUILD=build         folder of ann_interleaved (scripts/setup/build.sh)
#   RESULTS=runs        output folder, laid out like logs/: "RESULTS=runs python3 scripts/analysis/<script>" reads it
#   NODE=0              NUMA node of the indexes and of the query threads
#   BASE_NODE=1         NUMA node of the raw vectors of the large MSMARCO sets, which are read only while an index is built
#                       (on a machine with one node: 0)
#   CPU=                CPU of the single query thread (default: the second physical core of NODE)
#   BUILD_THREADS=20    threads of index construction
#   ONLY_B="4 5"        only these memory budgets (tune.sh then writes a selection.txt with only these)
#   DRY=1               write and print the arms of every run, run nothing
# A finished run leaves <name>.done next to its files and is not repeated.  Run one script at a time on an idle machine.
set -Eeuo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
BUILD=${BUILD:-build}; RESULTS=${RESULTS:-runs}; NODE=${NODE:-0}; BASE_NODE=${BASE_NODE:-1}; BUILD_THREADS=${BUILD_THREADS:-20}; DRY=${DRY:-}
PY=${PY:-.venv/bin/python}
SAQ_DATA=third_party/SAQ/data
trap 'echo "FAILED: $(basename "${BASH_SOURCE[0]}"), line $LINENO" >&2' ERR
# passive waiting, huge pages for large allocations, and a folder for the build's temporary files
export OMP_WAIT_POLICY=PASSIVE GLIBC_TUNABLES=glibc.malloc.hugetlb=1 ERA_SPILL_DIR=$PWD/spill
if [ -z "$DRY" ]; then mkdir -p "$RESULTS" spill; fi

SMALL="gist1m openai1536 deep256 msmarco1m deep10m"                            # Exp-12; deep10m is DEEP-96
PREFIXES="msmarco1250k_rq msmarco2500k_rq msmarco5m_rq"                        # Exp-10
LARGE="msmarco10m_rq msmarco10m"                                               # Exp-9 (TREC queries), Exp-11 (held-out passages)
MSMARCO_PLANS="2:128x5-448x3-448x0 3:192x6-384x4-128x2-320x0 4:192x8-384x5-256x2-192x0 5:128x9-256x7-320x5-192x2-128x0"
MSMARCO_BYTES="2:300 3:444 4:572 5:708"

# dataset <name of the folder in data/>: sets
#   GROUP, OUT         1m | scale | 10m, and the output folder below $RESULTS
#   SAQ, PCA           folder of SAQ's files, prefix of the PCA files used by ERA
#   PLANS, BYTES       per budget B: the segment plan (SAQ's), and the memory budget (bytes per vector of SAQ's index)
#   LIB, CAQ           code widths of RaBitQ-Library and of CAQ in the report runs
#   NPROBE             the sweep of clusters probed
#   FIRST, COUNT       the report queries (tuning: always 0-499)
#   TRIALS, TUNE_TRIALS   placement trials of the report and of the tuning runs
#   MULTIPLIER         folder name of the multiplier runs (Exp-13)
dataset() {
  local sweep=1,2,4,8,12,16,24,32,48,64,96,128,192,256 name=$1
  DS=$1; GROUP=1m; OUT=1m/$1; LIB="2 3 4 5 7"; CAQ="2 3 4 5"; NPROBE=$sweep,384,512; FIRST=500; COUNT=500; TRIALS=3; TUNE_TRIALS=3; MULTIPLIER=$1; PCA=
  case $1 in
    gist1m)
      name=gist; MULTIPLIER=gist
      PLANS="2:64x8-192x4-256x2-448x0 4:64x9-192x6-320x4-256x2-128x0 5:64x9-192x7-320x5-320x3-64x0"; BYTES="2:308 4:556 5:660" ;;
    openai1536)
      TRIALS=5; TUNE_TRIALS=5; MULTIPLIER=openai
      PLANS="2:128x6-256x4-576x2-576x0 3:128x7-256x5-448x3-448x2-256x0 4:192x8-448x5-384x3-512x2 5:192x9-448x6-384x4-512x3"
      BYTES="2:444 3:644 4:820 5:1012" ;;
    deep256) LIB="2 3 4 5 6 7"; CAQ="2 3 4 5 6"; PLANS="4:64x6-192x3 5:64x7-192x4"; BYTES="4:164 5:196" ;;
    msmarco1m) PLANS=$MSMARCO_PLANS; BYTES=$MSMARCO_BYTES ;;
    deep10m)      # one segment, nothing to allocate: ERA stores b bits per dimension, p<b> after a rotation into 128 dimensions,
                  # i<b> after a rotation in 96 dimensions; SAQ pads the 96 dimensions to 128
      name=deep10m_p128; PCA=data/deep10m/pca96/deep10m; LIB="2 3 4 5 6 7"; NPROBE=$sweep; FIRST=1000
      PLANS="2:96 3:96 4:96 5:96"; BYTES="2:52 3:68 4:84 5:100" ;;
    msmarco*_rq|msmarco10m)      # MSMARCO-10M and its prefixes, 1,677 TREC queries; msmarco10m: 1,000 held-out passages
      PLANS=$MSMARCO_PLANS; BYTES=$MSMARCO_BYTES; COUNT=1177; NPROBE=$NPROBE,768,1024; TUNE_TRIALS=2
      MULTIPLIER=${1#msmarco}; MULTIPLIER=${MULTIPLIER%_rq}
      GROUP=scale; OUT=scale/$MULTIPLIER
      if [ "$MULTIPLIER" = 10m ]; then
        GROUP=10m; TRIALS=2; TUNE_TRIALS=1; PCA=$SAQ_DATA/msmarco10m/msmarco10m; OUT=10m/rq
        if [ "$1" = msmarco10m ]; then OUT=10m/ho; COUNT=500; NPROBE=$sweep,384,512; fi
        MULTIPLIER=10m_${OUT#10m/}
      fi ;;
    *) echo "unknown dataset $1 (known: $SMALL $PREFIXES $LARGE)" >&2; return 1 ;;
  esac
  SAQ=$SAQ_DATA/$name; SAQ_NAME=$name; PCA=${PCA:-$SAQ/$name}
  OUT=$RESULTS/$OUT; RULE=$OUT/design_rule.txt
  if [ "$GROUP" = 1m ]; then RULE=$RESULTS/1m/design_rule/$DS.txt; fi
}

of() { local e; for e in $1; do if [ "${e%%:*}" = "$2" ]; then echo "${e#*:}"; fi; done; }      # of "B:x ..." B -> x
budgets() { local e; for e in $PLANS; do case " ${ONLY_B:-${e%%:*}} " in *" ${e%%:*} "*) echo "${e%%:*}" ;; esac; done; }
join() { local IFS=,; echo "$*"; }

# selected SAQM | OURSC: "B:value ..." from the last selection of the dataset (tune.sh)
selected() {
  if [ ! -s "$OUT/selection.txt" ]; then echo "no selection for $DS: run scripts/run/tune.sh $DS first" >&2; return 1; fi
  grep '^SAQM=' "$OUT/selection.txt" | tail -1 | awk -F'"' -v k="$1=" '{for (i = 1; i < NF; i++) if ($i ~ (k "$")) print $(i + 1)}'
}

# parts of a configuration l<L>[s<M>z2.5]: planes l2s64z2.5 -> 2, sketch l2s64z2.5 -> 64 (0: no sketch)
planes() { echo "${1:1:1}"; }
sketch() { local x=${1#l?}; case $x in s*) x=${x#s}; echo "${x%z*}" ;; *) echo 0 ;; esac; }
# era_arm <plan> <configuration> [flags of methods/era/era_arm.hpp]
era_arm() {
  case $2 in
    i*) echo "base:96x${2#i}:csrih" ;;
    p*) echo "base:96x${2#p}p128:csrih" ;;
    *) echo "era:$1:$(planes "$2"):$(sketch "$2")${3:+:$3}" ;;
  esac
}

# CPUs of a NUMA node, comma separated: all of them, or one per physical core
node_cpus() { lscpu -p=CPU,CORE,NODE | awk -F, -v n="$1" '!/^#/ && $3 + 0 == n {printf "%s%s", s, $1; s = ","}'; }
node_cores() { lscpu -p=CPU,CORE,NODE | awk -F, -v n="$1" '!/^#/ && $3 + 0 == n && !seen[$2]++ {printf "%s%s", s, $1; s = ","}'; }
query_cpu() { echo "${CPU:-$(node_cores "$NODE" | cut -d, -f2)}"; }
query_cpus() { node_cores "$NODE" | cut -d, -f"3-$(($1 + 2))"; }      # for <n> query threads: n cores, the first two left to the system

# bench <output folder with {k}> <name> <first query> <queries> <placement trials> <arms> [options of ann_interleaved]
# one process for all arms and both k; needs dataset
bench() {
  local out=$1 name=$2 first=$3 count=$4 trials=$5 arms=$6; shift 6
  local d10=${out//\{k\}/10} d100=${out//\{k\}/100}
  if [ -f "$d100/$name.done" ]; then echo "  $name in $out: done before"; return 0; fi
  mkdir -p "$d10" "$d100"
  echo "arms: $arms" | tee "$d10/arms_$name.txt" > "$d100/arms_$name.txt"
  if [ -n "$DRY" ]; then echo "  $out $name, queries $first-$((first + count - 1)): $arms"; return 0; fi
  if [ "$GROUP" != 1m ]; then set -- --base-node "$BASE_NODE" "$@"; fi
  echo "  $(date +%T) $name -> $out"
  taskset -c "$(node_cpus "$NODE")" "$BUILD/ann_interleaved" --data "data/$DS" --nq "$count" --q-begin "$first" --repeats 3 \
      --build-threads "$BUILD_THREADS" --search-cpu "$(query_cpu)" --mem-node "$NODE" --nprobe "$NPROBE" --ks 10,100 --arms "$arms" \
      --saq-dir "$SAQ" --saq-name "$SAQ_NAME" --seg-pca-prefix "$PCA" --placement-trials "$trials" "$@" --out-dir "$out" > "$d10/$name.log" 2>&1
  ln -sf "../$(basename "$d10")/$name.log" "$d100/$name.log"
  touch "$d100/$name.done"
}

# counters <folder> <first query> <queries> <k> <nprobe> <arm>: the counters and the cycle profile of one arm at one nprobe.
# They belong to one index object, hence one process per setting.  Prints
#   [era stats] blocks ... | [era prof] kcycles/query: ... | recall=... qps=... scanned=... refined=...
counters() {
  local d=$1 first=$2 count=$3 k=$4 np=$5 arm=$6 node=()
  mkdir -p "$d"
  echo "arms: a=$arm" > "$d/arms.txt"
  if [ -n "$DRY" ]; then echo "$arm, k = $k"; return 0; fi
  if [ ! -f "$d/done" ]; then
    if [ "$GROUP" != 1m ]; then node=(--base-node "$BASE_NODE"); fi
    ERA_STATS=1 ERA_PROF=1 taskset -c "$(node_cpus "$NODE")" "$BUILD/ann_interleaved" --data "data/$DS" --nq "$count" --q-begin "$first" --repeats 3 \
        --build-threads "$BUILD_THREADS" --search-cpu "$(query_cpu)" --mem-node "$NODE" ${node[@]+"${node[@]}"} --nprobe "$np" --placement-nprobe "$np" \
        --k "$k" --arms "a=$arm" --saq-dir "$SAQ" --saq-name "$SAQ_NAME" --seg-pca-prefix "$PCA" --placement-trials 1 --out-dir "$d" > "$d/run.log" 2>&1
    touch "$d/done"
  fi
  echo "$(grep 'era stats' "$d/run.log" | tail -1) | $(grep 'era prof' "$d/run.log" | tail -1) | $(awk -F, 'NR == 2 {print "recall="$13" qps="$14" scanned="$18" refined="$19}' "$d/a.csv")"
}
