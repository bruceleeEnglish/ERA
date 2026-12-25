#!/bin/bash
# Downloads what MSMARCO-10M needs into data/raw/msmarco/ (23.4 GB): the embedding shards 00-05 of the TREC-RAG 2024 corpus
# (Cohere Embed V3, fp16 .npy, 11.4M vectors, of which the first 10,001,000 are used) and the embeddings of the 1,677 queries
# of TREC-DL 2021-2023.  Files are fetched in parallel byte ranges; complete files are not fetched again.
#   bash scripts/data/download_msmarco10m.sh                  HF_ENDPOINT=<address> takes them from a mirror
set -euo pipefail
cd "$(dirname "$0")/../.."
D=data/raw/msmarco
URL=${HF_ENDPOINT:-https://huggingface.co}/datasets/CohereLabs/msmarco-v2.1-embed-english-v3/resolve/main
mkdir -p $D
size() { stat -c %s "$1" 2>/dev/null || echo 0; }
range() {      # range <url> <file> <first byte> <last byte>: retried until it has the right size
  local n want=$(($4 - $3 + 1))
  for n in 1 2 3 4 5 6 7 8; do
    if [ "$(size "$2")" = "$want" ]; then return 0; fi
    curl -q -sS -L --fail --max-time 900 -r "$3-$4" -o "$2" "$1" || true
  done
  [ "$(size "$2")" = "$want" ]
}
export -f size range
get() {        # get <name> <file> <bytes>
  local dst=$D/$2 step=$((256 * 1024 * 1024)) i n
  if [ "$(size "$dst")" = "$3" ]; then echo "$2: already there"; return 0; fi
  echo "$2: downloading $3 bytes"
  n=$((($3 + step - 1) / step))
  for ((i = 0; i < n; i++)); do
    echo "$URL/$1 $dst.part$i $((i * step)) $(((i + 1) * step < $3 ? (i + 1) * step - 1 : $3 - 1))"
  done | xargs -P 6 -L 1 bash -c 'range "$@"' _
  for ((i = 0; i < n; i++)); do cat "$dst.part$i"; done > "$dst.tmp"
  [ "$(size "$dst.tmp")" = "$3" ]
  mv "$dst.tmp" "$dst"
  for ((i = 0; i < n; i++)); do rm "$dst.part$i"; done
}
i=0
for bytes in 3604848768 4076988544 3887368320 4066207872 3844892800 3818895488; do
  get "passages_npy/msmarco_v2.1_doc_segmented_0$i.npy" "msmarco_v2.1_doc_segmented_0$i.npy" $bytes
  i=$((i + 1))
done
get queries_parquet/queries.parquet queries.parquet 60262742
