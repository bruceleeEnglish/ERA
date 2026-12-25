# Reproducing the experiments

1. [Requirements](#1-requirements)
2. [Installation](#2-installation)
3. [Tables and figures from the logs, no server needed](#3-tables-and-figures-from-the-logs-no-server-needed)
4. [A first run](#4-a-first-run)
5. [One dataset with all methods](#5-one-dataset-with-all-methods)
6. [All experiments](#6-all-experiments)
7. [Which script produces what](#7-which-script-produces-what)
8. [What will differ on your machine](#8-what-will-differ-on-your-machine)

## 1. Requirements

| | |
|---|---|
| processor | x86-64 with AVX-512 (F, BW, DQ, VL, VNNI): Intel Cascade Lake or newer, AMD Zen 4 or newer |
| system | Linux, GCC 11 or newer (C++17), CMake 3.20 or newer, Python 3.10 to 3.13, `curl`, `git` (for hashing files) |
| memory | 48 GB on one NUMA node for the 1M datasets, 128 GB for MSMARCO-10M |
| disk | see [DATASETS.md](DATASETS.md#disk-and-memory) |

Our machine: two Intel Xeon Gold 5218R (20 cores each, 2.1 GHz), 128 GB of memory in two NUMA nodes, Ubuntu 22.04, GCC 11.4.0, CMake 3.22.1, Python 3.10.12.

## 2. Installation

```bash
bash scripts/setup/setup_env.sh          # Python packages in .venv (Faiss, numpy, matplotlib, ...)
bash scripts/setup/get_third_party.sh    # RaBitQ-Library at a pinned commit, verified; Faiss headers
bash scripts/setup/get_saq.sh            # optional, needed for sections 5 and 6: SAQ and CAQ, official code at a pinned commit
bash scripts/setup/get_e8q.sh            # optional, needed for sections 5 and 6: E8Q, official code at a pinned commit, verified
bash scripts/setup/build.sh              # build/ann_interleaved and the tests, which it runs
```

The five steps take about nine minutes, most of it for downloads and the compiler. Nothing is installed outside the repository. If GitHub is slow, set `https_proxy` as usual.

## 3. Tables and figures from the logs, no server needed

```bash
bash scripts/analysis/all.sh             # needs python3 with numpy and matplotlib; about ten seconds
```

It checks the bytes of 520 result files against the layout formula, applies the selection rule to the tuning runs again, and rewrites [`RESULTS.md`](RESULTS.md), its figures, almost every measured number that the text of the paper quotes ([`text_numbers.txt`](text_numbers.txt)), and the summaries in [`logs/`](../logs). On the shipped logs, all tables and numbers come out unchanged. The figures use the font Linux Libertine if it is installed (`fonts-linuxlibertine` on Ubuntu) and a font that comes with Matplotlib otherwise, so their pixels can differ.

The proofs and constants have checks of their own, see [`theory/`](../theory/README.md#8-files-and-references).

## 4. A first run

DEEP-256 is the smallest dataset (1.2 GB). Without SAQ, two steps prepare it:

```bash
.venv/bin/python scripts/data/prepare_datasets.py deep256
.venv/bin/python scripts/data/make_pca.py data/deep256 data/deep256/pca/deep256

build/ann_interleaved --data data/deep256 --nq 500 --q-begin 500 --k 10 --repeats 3 \
    --nprobe 16,32,64,128,256 --search-cpu 2 --build-threads 20 --seg-pca-prefix data/deep256/pca/deep256 \
    --arms era=era:64x6-192x3:1:0,sketch=era:64x6-192x3:2:32,base=base:64x6-192x3,lib=lib:4 --out-dir runs/first
```

Every arm writes one CSV file with a line per nprobe: recall, QPS, latency, vectors scanned and refined. [METHOD.md](METHOD.md#6-arms-of-the-benchmark) explains the arms.

For your own data, write `base.fvecs`, `query.fvecs`, `gt.ivecs`, `centroids.fvecs` and `labels.ivecs` into a folder and choose a plan. The plans of SAQ are a good choice; a plan can also be written by hand: its dimensions must add up, and it may have up to 8 coded segments, each with 64 to 1,024 dimensions and at most 9 bits per dimension.

## 5. One dataset with all methods

```bash
bash scripts/data/prepare.sh gist1m      # download, ground truth, clusters, PCA, indexes of SAQ and CAQ
bash scripts/run/tune.sh gist1m          # selects SAQ's multiplier and ERA's L and M on tuning queries
bash scripts/run/report.sh gist1m        # all methods but E8Q at all budgets on the report queries
bash scripts/run/e8q.sh gist1m           # E8Q with ERA
bash scripts/run/ablation.sh gist1m:4    # the steps from the base variant to ERA
```

New results go to `runs/`, which has the same structure as `logs/`. The analysis scripts read them with `RESULTS=runs`, for example `RESULTS=runs .venv/bin/python scripts/analysis/summary_1m.py`.

The scripts print what they do, skip what is finished, and stop at the first error. `DRY=1` prints the arms of every run of `scripts/run/` without running it; this needs the design rules and selections of an earlier run in the output folder. The settings (NUMA nodes, threads, folders) are environment variables, listed at the top of [`scripts/run/lib.sh`](../scripts/run/lib.sh). On a machine with one NUMA node, set `BASE_NODE=0`.

## 6. All experiments

```bash
bash scripts/data/prepare.sh gist1m openai1536 deep256 msmarco1m deep10m
bash scripts/data/prepare.sh msmarco10m msmarco1250k_rq msmarco2500k_rq msmarco5m_rq
bash scripts/run/all.sh                  # or some of its parts: small, large, prefixes, model (large and prefixes need small first)
RESULTS=runs PY=.venv/bin/python bash scripts/analysis/all.sh runs/report
```

Run one script at a time on an idle machine. The times we needed:

| part | experiments | hours |
|---|---|---:|
| `small`: the 1M datasets and DEEP-96 | tuning 5, report 5, E8Q 1.1, ablation 1, multiplier 1, simulator 0.2 | 13 |
| `large`: MSMARCO-10M, two query sets | tuning 8.5, report 10, 16 threads 2.7, E8Q 1.4, ablation 10.5, multiplier 2.6, profile 1 | 37 |
| `prefixes`: 1.25M, 2.5M, 5M | tuning 7, report 10, E8Q 0.8, multiplier 3 | 21 |
| `model`: variance and codes | numpy only | 1 |

## 7. Which script produces what

| experiment | in the paper | script | logs |
|---|---|---|---|
| Exp-1 energy profile, Exp-2 variance | Table 4, Figure 3 | `run/variance.sh` | [`variance/`](../logs/variance) |
| Exp-3 constants and calibration of the sketch | Figure 4 | `run/variance.sh codes` | [`codes/`](../logs/codes) |
| Exp-4 simulator against the engine | text; [theory, section 6](../theory/README.md#6-does-the-model-predict-the-engine) | `run/simulator.sh` | [`1m/simval/`](../logs/1m/simval) |
| Exp-5 design rule | text | `run/tune.sh` | `design_rule.txt`, `selection.txt` of every dataset |
| Exp-6 ablation, 1M datasets | Figure 5 | `run/ablation.sh` | [`1m/ladder/`](../logs/1m/ladder) |
| Exp-7 ablation, MSMARCO-10M | Figure 7 | `run/ablation.sh` | [`10m/rq/ladder/`](../logs/10m/rq/ladder) |
| Exp-8 scan statistics | Table 5 | `run/profile.sh` | [`10m/prof_lines.txt`](../logs/10m/prof_lines.txt), `10m/rq/prof/` |
| Exp-9 MSMARCO-10M, TREC queries | Figure 6, Table 7 | `run/tune.sh`, `run/report.sh`, `THREADS=16 run/report.sh` | [`10m/rq/`](../logs/10m/rq) |
| Exp-10 growing data | Table 6 | the same on the prefixes | [`scale/`](../logs/scale), for n = 10M `10m/rq/` |
| Exp-11 held-out passages | text | the same on `msmarco10m` | [`10m/ho/`](../logs/10m/ho) |
| Exp-12 other datasets | Figure 8 | `run/tune.sh`, `run/report.sh` | [`1m/`](../logs/1m) |
| Exp-9 to Exp-12, E8Q | Figure 8, text | `run/e8q.sh`, `THREADS=16 run/e8q.sh` | [`e8q/`](../logs/e8q) |
| Exp-13 SAQ's multiplier | Table 8 | `run/multiplier.sh` | [`saqm/`](../logs/saqm) |
| Exp-14 gain against nprobe | Figure 9 | arms `ours`, `ablsk` of the report; `a4`, `a1` of the 10M ablation | `1m/*/final/`, `10m/rq/ladder/` |
| Exp-15 build time | text | column `build_s` of the report | all `final/` folders |

`scripts/run/…` calls `build/ann_interleaved`; the numbers are read from its CSV files by `scripts/analysis/…`.

## 8. What will differ on your machine

- **Recall, bytes and counters** of ERA, the base variant and RaBitQ-Library are deterministic for given centroids and PCA files. The k-means of Faiss and the signs of the PCA's eigenvectors can differ between machines and numbers of threads, which moves recall in the third or fourth decimal. SAQ's index builder is parallel and not deterministic: a rebuilt index of SAQ gives slightly different recall.
- **A test of the whole procedure.** We ran every step of section 5 for DEEP-256 again from a fresh copy of this repository. The new PCA matrix had the signs of 3 of its 256 rows flipped. The selection chose the same `L` and `M` and, for SAQ, the multiplier 2 instead of 3; the two differ by less than 1% in speed. The recall of ERA and of the base variant moved by at most 0.004, RaBitQ-Library, LVQ and PQ-FS returned exactly the logged recall, and the QPS at k = 10 was within 2.3% of the logged one in the median over the sweep for ERA, the base variant, SAQ, CAQ and RaBitQ-Library (the runs at k = 100 shared the machine with other jobs).
- **QPS** depends on the machine, of course. The ratios depend on it less, but not nothing: the fixed cost of a query (projection, routing) and the cost per scanned vector scale differently with cache size and memory bandwidth.
- **Noise.** On our machine, the same configuration in two processes differs by 0.9% in the median and by less than 3.9% in 95% of the cases ([PROTOCOL.md](PROTOCOL.md#6-how-well-do-the-measurements-repeat)). Without huge pages and placement trials, differences of 10% and more are possible.
