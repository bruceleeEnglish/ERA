# ERA: Energy-Aware Read Allocation for Quantized Vector Search

**A quantized scan throws away almost every vector after reading a few bits of its code. ERA decides which bits those should be.**

Recent quantizers store more bits for the few dimensions that carry most of the energy. Their scans, however, still read a segment of dimensions at one bit each or not at all, a rule made for codes whose dimensions are all alike. ERA solves the allocation of the bits that are *read* as a problem of its own, with a closed-form optimum: a full bit or more for each leading dimension, and only a fraction of a bit for each of the many others. Its first pass reads fewer bits and skips more vectors, and its bound needs no statistic of the dataset.

![QPS against recall on MSMARCO-10M with TREC queries, budgets B2 to B5](docs/figures/fig_qps_recall_10m_rq.png)

*QPS against recall on MSMARCO-10M (10M passages, 1,024 dimensions, TREC queries, one thread) at four memory budgets. Up and to the right is better.*

## Results at a glance

Speedup of ERA at **equal memory budgets and equal recall** on MSMARCO-10M with TREC queries, geometric mean over four budgets, k = 10 and 100, and recall 0.8 to 0.97 (range in brackets):

| | over SAQ | over Extended RaBitQ (RaBitQ-Library) | over CAQ |
|---|---|---|---|
| 1 query thread | **1.40x** (1.30 to 1.63) | **1.75x** (1.03 to 4.55) | **1.97x** (1.21 to 4.79) |
| 16 query threads | **1.55x** (1.37 to 1.94) | **2.43x** (1.11 to 8.38) | **2.72x** (1.45 to 7.90) |

ERA is the fastest method in every one of these comparisons. Why it is faster, on the same dataset (k = 10, 384 clusters probed), against the same engine with the usual one-bit first pass:

| | one-bit first pass | ERA |
|---|---|---|
| blocks of 32 vectors skipped after the first stage | 17% to 49% | **92% to 96%** |
| code bits read per scanned vector | 383 to 470 | **228 to 276** |
| vectors refined with their full code, per query | 637 to 876 | **378 to 402** |

ERA also stores the factors of the first pass in 16 instead of 32 bits. This engineering step is not part of the allocation and gives another 1.13x to 1.20x on this dataset from recall 0.9 on.

[E8Q](https://github.com/LuShuhang/E8Q), a concurrent quantizer, stores at most one bit per dimension, about half of what budget B2 allows. On the same queries, its recall ends at 0.78 for k = 10 and 0.82 for k = 100, against 0.92 and 0.94 for ERA at B2. At recall 0.8, which it reaches for k = 100, ERA is **6.7x** as fast.

The main numbers, figures and per-budget tables: **[docs/RESULTS.md](docs/RESULTS.md)**. The page is generated from the raw [logs](docs/LOGS.md); no measured number in its tables is typed by hand.

## What makes ERA different

- **The first pass follows from a theorem, not from a heuristic.** The optimal allocation of reads has a closed form, and it explains when the one-bit rule is wasteful: as soon as the energy per dimension of two segments differs by more than a factor of 1.89. On real segment plans, it differs by factors of 3.7 to 148.
- **A sketch with a proven limit.** All coded dimensions after the leading segment share one short code. Each table lookup selects a vertex of a simplex instead of four signs, which lowers the error constant by 23.5% at the same bytes and the same speed. A converse shows that no code of this kind can be better by more than 14.1%.
- **The predictions hold without fitted constants.** On 16 segment plans, the measured variance is within 2% of the predicted one for 95% of 2,942 measurements. A simulator based on the model predicts the pruning of the engine to within 3.2 percentage points.
- **One bound, no dataset parameter.** The bound uses the same two coefficients on every dataset and only factors that are stored with the code.
- **Same segments, no more memory.** ERA stores the segments of SAQ with the codes of RaBitQ and adds a sketch of at most 128 bits per vector and, on GIST, a second code of the leading segment with two or three bits per dimension. At every budget it needs no more bytes than the index of SAQ.
- **Machine-checked.** The allocation theorem, its corollaries and the converse are [verified in Lean 4](theory/lean/README.md).

## Quick start

Linux, a processor with AVX-512, GCC 11 or newer, CMake 3.20 or newer, Python 3.10 to 3.13.

```bash
bash scripts/setup/setup_env.sh          # Python packages in .venv
bash scripts/setup/get_third_party.sh    # RaBitQ-Library at a pinned commit, verified; Faiss headers
bash scripts/setup/build.sh              # builds the benchmark and runs the tests
```

A first comparison on DEEP-256 (1M vectors, 1.2 GB download):

```bash
.venv/bin/python scripts/data/prepare_datasets.py deep256
.venv/bin/python scripts/data/make_pca.py data/deep256 data/deep256/pca/deep256

build/ann_interleaved --data data/deep256 --nq 500 --q-begin 500 --k 10 --repeats 3 \
    --nprobe 16,32,64,128,256 --search-cpu 2 --build-threads 20 --seg-pca-prefix data/deep256/pca/deep256 \
    --arms era=era:64x6-192x3:1:0,base=base:64x6-192x3,lib=lib:4 --out-dir runs/first
```

The method itself is header-only, see [how to call it from C++](docs/METHOD.md#7-calling-the-index-from-c):

```cpp
era::EraOptions options;
options.lead_planes = 1;          // bit planes read from the leading segment
options.sketch_bits = 64;         // bits of the sketch of all other coded segments
options.half_factors = true;      // first-pass factors in fp16
era::EraIndex index(D, nlist, options);
index.set_pca(A, mean);
index.build(base, n, centroids, labels, "192x8-384x5-256x2-192x0", /*seed=*/42, /*threads=*/20);
index.search(query, k, nprobe, ids.data(), nullptr);
```

No server at hand? Tables 4 to 8 and Figures 3 to 9 of the paper can be rebuilt from the logs in ten seconds:

```bash
bash scripts/analysis/all.sh             # needs python3 with numpy and matplotlib
```

## Documentation

| | |
|---|---|
| [docs/RESULTS.md](docs/RESULTS.md) | the main results, generated from the logs; further numbers, such as those on the held-out passages, are in [text_numbers.txt](docs/text_numbers.txt) |
| [docs/METHOD.md](docs/METHOD.md) | how the code works: storage layout, scan, options, C++ interface |
| [docs/PROTOCOL.md](docs/PROTOCOL.md) | how methods are compared: equal memory, interleaved timing, one selection rule, repeatability, history |
| [docs/REPRODUCE.md](docs/REPRODUCE.md) | which script produces which table, and how long it takes |
| [docs/DATASETS.md](docs/DATASETS.md) | sources, preparation, checksums, segment plans |
| [docs/LOGS.md](docs/LOGS.md) | what the raw logs contain |
| **[theory/](theory/README.md)** | **theory extension**: the proofs that the paper leaves out, wider tables, the limits of the closed form, the model against the engine, and the Lean 4 formalization |

```text
methods/era/        ERA and the base variant (header-only C++17, AVX-512)
methods/            the arms of RaBitQ-Library, SAQ, CAQ, E8Q, Faiss and LVQ
common/             datasets and the interleaved timing protocol
experiments/        the benchmark program
scripts/            setup, data, run (experiments), model (theory on data), analysis (tables and figures)
theory/             theory extension, numerical checks, Lean 4 proofs
logs/               raw output of every run of the paper
tests/              tests of the engine, of the E8Q arm and of the run scripts
```

## How the comparison is kept fair

- SAQ, CAQ, RaBitQ-Library, E8Q and Faiss run as **unmodified official code** at pinned versions; scripts compare RaBitQ-Library and E8Q file by file with their commits. LVQ is our own implementation, because its library is now closed source.
- A method takes part at a memory budget only if it needs **no more bytes** than SAQ there.
- The methods of a comparison are timed **in one process, in turns**, on the same clusters, with everything that depends on the query inside the timer.
- The parameters of SAQ and ERA are chosen by **one rule on separate tuning queries**. We also show SAQ with every value of its parameter.
- The same configuration measured in two processes differs by 0.9% in the median.

## When ERA does not help

- **Few scanned vectors.** The first stage saves work per scanned vector. On datasets of one million vectors, the fixed cost of a query weighs more. ERA is still faster than SAQ there (in 118 of 119 comparisons), but only on par with RaBitQ-Library: often a few percent slower at recall 0.8 to 0.9, mostly faster from 0.95 on. At recall 0.9 on MSMARCO, the gain over the one-bit first pass grows from 1.16x at 1.25M vectors to 1.43x at 10M. E8Q is up to 16% faster than ERA in 17 comparisons at recall 0.8 to 0.9, mainly on MSMARCO-1M, all of them with at most 24 clusters probed by ERA.
- **Budgets below two bits per dimension** were not tested: all comparisons start at the memory of SAQ with two bits.
- **A single segment.** With one segment, as on DEEP-96, there is nothing to allocate.
- **Index construction** takes 1.9 to 5.4 times as long as for RaBitQ-Library, because ERA transforms the vectors, encodes every segment on its own and packs the codes stage by stage. The lead planes and the sketch matter little: built in the same process, ERA takes 0.93 to 1.16 times as long as the same engine with the usual one-bit first pass.

## About this version

The code is a cleaned version of the one that produced the logs. On all six datasets, ERA and the base variant reproduce the recall, the bytes, and the counts of scanned and refined vectors of the logs exactly, at all 672 points compared. Known differences between the implementation and the theory are listed in [docs/METHOD.md](docs/METHOD.md#8-implementation-details-that-affect-speed).

## Verification

The theory of the paper, its experiments and the logs in this repository were checked with AI tools (Claude, Anthropic) and manually by the authors. With the AI tools, all formulas, proofs and constants were derived again, the measured numbers of the paper were recomputed from the logs, and the selection rule was applied again to the tuning runs. The allocation theorem, its corollaries and the converse are also machine-checked in [Lean 4](theory/lean/README.md).

The errors found were corrected. Apart from the number of threads of the baseline OPQ-FS, which is described in [docs/PROTOCOL.md](docs/PROTOCOL.md#7-what-to-know-when-reading-the-numbers) and changes no conclusion, we know of no remaining error.

## Citation

```bibtex
@misc{era2027,
  title  = {Energy-Aware Read Allocation for Quantized Vector Search},
  author = {Yiqi Li and Shengkun Zhu and Feiteng Nie and Ying Wang},
  year   = {2027},
  note   = {Preprint}
}
```

## License

[Apache License 2.0](LICENSE). The FastScan kernels are derived from [RaBitQ-Library](https://github.com/VectorDB-NTU/RaBitQ-Library), see [NOTICE](NOTICE). The setup scripts download other libraries under their own licenses ([third_party/README.md](third_party/README.md)).
