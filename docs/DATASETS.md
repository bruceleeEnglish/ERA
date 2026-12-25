# Datasets

Six datasets, all public. `scripts/data/prepare.sh <name>` downloads one, writes the files that every method reads, and builds the indexes of SAQ and CAQ with their own code.

| name in the paper | folder in `data/` | vectors | dimensions | queries | source |
|---|---|---:|---:|---|---|
| GIST | `gist1m` | 1,000,000 | 960 | 1,000 of the dataset | [ann-benchmarks](http://ann-benchmarks.com/gist-960-euclidean.hdf5), 3.8 GB |
| OpenAI-1536 | `openai1536` | 999,000 | 1,536 | 1,000 held out | [Qdrant/dbpedia-entities-openai3-text-embedding-3-large-1536-1M](https://huggingface.co/datasets/Qdrant/dbpedia-entities-openai3-text-embedding-3-large-1536-1M) |
| DEEP-256 | `deep256` | 1,000,000 | 256 | 1,000 of the dataset | [deep1M of the GQR project](https://www.cse.cuhk.edu.hk/systems/hash/gqr/dataset/deep1M.tar.gz), 1.2 GB |
| DEEP-96 | `deep10m` | 9,990,000 | 96 | 10,000 of the dataset | [ann-benchmarks](http://ann-benchmarks.com/deep-image-96-angular.hdf5), 3.8 GB |
| MSMARCO-1M | `msmarco1m` | 1,000,000 | 1,024 | 1,000 held out | first 1,001,000 vectors of [CohereLabs/msmarco-v2.1-embed-english-v3](https://huggingface.co/datasets/CohereLabs/msmarco-v2.1-embed-english-v3) |
| MSMARCO-10M, TREC queries | `msmarco10m_rq` | 10,000,000 | 1,024 | 1,677 of TREC Deep Learning 2021 to 2023 (477, 500 and 700) | the same, 23.4 GB (`download_msmarco10m.sh`) |
| MSMARCO-10M, held-out passages | `msmarco10m` | 10,000,000 | 1,024 | 1,000 held out | the same base vectors |
| prefixes of MSMARCO-10M | `msmarco{1250k,2500k,5m}_rq` | 1.25M, 2.5M, 5M | 1,024 | the 1,677 TREC queries | made from `msmarco10m` |

The licenses of the data are those of their sources; this repository contains no data.

## Preparation

The same for all datasets ([`prepare_datasets.py`](../scripts/data/prepare_datasets.py), [`prepare_msmarco10m.py`](../scripts/data/prepare_msmarco10m.py)):

- Datasets with cosine similarity (OpenAI, MSMARCO, DEEP-96) are normalized to unit length, so that the squared Euclidean distance ranks alike.
- "Held out" means: 1,000 random vectors (seed 1234) are taken out of the base and used as queries.
- The exact 100 nearest neighbors are recomputed on exactly these vectors.
- 4,096 clusters by Faiss k-means, 20 iterations, 256 training points per cluster, seed 1234. All methods share the centroids and the assignment.
- The 1,677 TREC queries of MSMARCO are put into a random order (seed 1234), so that tuning and report queries mix the three years. Of the 700 queries of 2023, the track generated 500 with language models (250 with T5, 250 with GPT-4).

Every folder then holds `base.fvecs`, `query.fvecs`, `gt.ivecs`, `centroids.fvecs`, `labels.ivecs` and `meta.json` (source, sizes, checksums).

## Checksums

First 16 hexadecimal digits of the SHA-256 of the first 64 MiB of a file, as written into `meta.json`. Our files have these values:

| folder | `base.fvecs` | `query.fvecs` | `gt.ivecs` |
|---|---|---|---|
| `gist1m` | `adb5b71d1186c8a7` | `0d1d620049de12da` | `ad34d17a06a5f75e` |
| `openai1536` | `1e34481e499012e9` | `7dd0817da5c8dcf1` | `53b14c5dc261ad3e` |
| `deep256` | `22cd7b56e9ea7871` | `2e822dd30816e512` | `014c92d659245b04` |
| `deep10m` | `2d0e97e9c1d7c019` | `9ac8ea3a9cd00d0d` | `fb0716210b1c7c39` |
| `msmarco1m` | `b6a5322d826b40dc` | `32a91742ab5449cf` | `d14501c1a43e4790` |
| `msmarco10m` | `b491761ec693532b` | `0c6c65591c38ba82` | `a40badf8d33e40ca` |
| `msmarco10m_rq` | the same | `37e4a18057444575` | `efa15653f4f95027` |
| `msmarco1250k_rq` | the same | `37e4a18057444575` | `213e85a3046b2ed4` |
| `msmarco2500k_rq` | the same | `37e4a18057444575` | `74d949b43970b398` |
| `msmarco5m_rq` | the same | `37e4a18057444575` | `049483f2052794b6` |

On our machine, a second preparation of the five datasets above MSMARCO-10M gave byte-identical files, the centroids and labels included. The centroids come from a parallel k-means and can differ in the last digits on another machine; recall then changes in the third or fourth decimal.

## Disk and memory

| | disk |
|---|---|
| DEEP-256, GIST, MSMARCO-1M, OpenAI-1536, DEEP-96, each with the files and indexes of SAQ and CAQ, without the downloads, which stay in `data/raw/` (26 GB together) | 4, 12, 13, 19, 21 GB |
| MSMARCO-10M: 23 GB download, 41 GB base vectors, 81 GB for SAQ (rotated vectors, indexes of SAQ and CAQ) | 145 GB |
| its prefixes of 1.25M, 2.5M and 5M vectors | 16, 31, 61 GB |
| temporary files while ERA builds an index of 10M vectors, in `spill/`, removed by the program | up to 59 GB |

Building and searching MSMARCO-10M took place on a machine with 128 GB of memory: the raw vectors lie on one NUMA node, the indexes of one budget on the other.

## Segment plans

ERA uses the plans that SAQ's builder prints for its own index. `scripts/data/saq_layout.py` reads them from SAQ's index files and checks them against the ones below, together with the bytes per vector.

| dataset | B2 | B3 | B4 | B5 |
|---|---|---|---|---|
| GIST | `64x8-192x4-256x2-448x0` | | `64x9-192x6-320x4-256x2-128x0` (*) | `64x9-192x7-320x5-320x3-64x0` (*) |
| OpenAI-1536 | `128x6-256x4-576x2-576x0` | `128x7-256x5-448x3-448x2-256x0` | `192x8-448x5-384x3-512x2` | `192x9-448x6-384x4-512x3` |
| DEEP-256 | | | `64x6-192x3` | `64x7-192x4` |
| MSMARCO, all sizes | `128x5-448x3-448x0` | `192x6-384x4-128x2-320x0` | `192x8-384x5-256x2-192x0` | `128x9-256x7-320x5-192x2-128x0` |

(*) SAQ stores the leading 64 dimensions with 11 bits, ERA with 9, the maximum of RaBitQ-Library.

DEEP-96 has one segment, so there is nothing to allocate: ERA stores the widest code within the budget (`96x2p128` at B2, which means a rotation into 128 dimensions, and `96x4`, `96x5`, `96x6` at B3 to B5). SAQ needs dimensions in multiples of 64 and gets the vectors padded with zeros to 128.
