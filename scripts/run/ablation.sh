#!/bin/bash
# The ablation (Exp-6, Exp-7): from the base variant to the selected configuration of ERA, one component per step, all steps in
# one process on the report queries.
#   a0_saq     the base variant: one bit per dimension of every segment, margins added
#   a1_pool    + pooled margin
#   a2_lead    + L planes of the leading segment         (if the selected configuration has L >= 2)
#   a3_sketch  + tail sketch with sign bits              (if it has a sketch)
#   a4_code    + simplex code of the sketch              (if it has a sketch)
#   a5_fp16    + 16-bit first-pass factors = ERA
# On MSMARCO-10M, SAQ runs in the same process; at B5 the indexes do not fit one NUMA node, so there a second process holds SAQ,
# a0 and a5.
#   bash scripts/run/ablation.sh                      the budgets of the paper
#   bash scripts/run/ablation.sh <dataset>:<B> [...]
source "$(dirname "$0")/lib.sh"
if [ $# = 0 ]; then set -- gist1m:4 openai1536:3 msmarco1m:4 deep256:5 msmarco10m_rq:4 msmarco10m_rq:2 msmarco10m_rq:3 msmarco10m_rq:5; fi

for e in "$@"; do
  dataset "${e%%:*}"; b=${e#*:}
  saqm=$(selected SAQM); ours=$(selected OURSC)
  p=$(of "$PLANS" "$b"); c=$(of "$ours" "$b"); L=$(planes "$c"); M=$(sketch "$c")
  echo "== ablation $DS B$b, L = $L, M = $M"
  base="lad_b${b}_a0_saq=base:$p"; full="lad_b${b}_a5_fp16=era:$p:$L:$M"
  a=("$base" "lad_b${b}_a1_pool=era:$p:1:0:csr8")
  if [ "$L" != 1 ]; then a+=("lad_b${b}_a2_lead=era:$p:$L:0:csr8"); fi
  if [ "$M" != 0 ]; then
    if [ "$L" = 1 ]; then a+=("lad_b${b}_a3_sketch=seg2x:csr8:$p:pool1:tg${M}z2.5"); else a+=("lad_b${b}_a3_sketch=seg2x:csr8$L:$p:p1:tg${M}z2.5"); fi
    a+=("lad_b${b}_a4_code=era:$p:$L:$M:csr8")
  fi
  a+=("$full")
  if [ "$GROUP" = 1m ]; then
    bench "$RESULTS/1m/ladder/${DS}_k{k}" all "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")"
    continue
  fi
  saq="saq_b$b=saq:$b:m$(of "$saqm" "$b")"
  if [ "$b" != 5 ]; then a+=("$saq"); fi
  bench "$OUT/ladder/${DS}_k{k}" "b$b" "$FIRST" "$COUNT" "$TRIALS" "$(join "${a[@]}")"
  if [ "$b" = 5 ]; then bench "$OUT/ladder/saq5_${DS}_k{k}" b5 "$FIRST" "$COUNT" "$TRIALS" "$(join "$base" "$full" "$saq")"; fi
done
