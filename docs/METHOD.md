# How the code works

This page explains the implementation: what is stored, what a query reads, and how to call it. The reasons behind the design are in the paper, the proofs that the paper leaves out in [`theory/`](../theory/README.md).

1. [The idea in one paragraph](#1-the-idea-in-one-paragraph)
2. [What is stored](#2-what-is-stored)
3. [What a query reads](#3-what-a-query-reads)
4. [Choosing L and M](#4-choosing-l-and-m)
5. [The files](#5-the-files)
6. [Arms of the benchmark](#6-arms-of-the-benchmark)
7. [Calling the index from C++](#7-calling-the-index-from-c)
8. [Implementation details that affect speed](#8-implementation-details-that-affect-speed)

## 1. The idea in one paragraph

A segmented code (a PCA, then many bits for the few leading dimensions and few or none for the rest) is accurate because energy is concentrated in the leading dimensions. The usual first pass of a scan ignores this: it reads a segment at one bit per dimension or not at all. ERA treats the first pass as an allocation problem of its own: given a number of bits to *read*, where should they go? The answer is to read whole bit planes of the leading segment and *less than one bit per dimension* of everything else. ERA does this with a tail sketch: a short code of all remaining coded dimensions together, whose code words are chosen so that each table lookup explains as much energy as possible. Both parts are combined into one lower bound per vector, and a block of 32 vectors is skipped when no bound beats the current k-th distance.

## 2. What is stored

An IVF index with 4,096 clusters. Per vector, ERA stores three codes of the residual to the centroid after the PCA:

| code | what it covers | read by |
|---|---|---|
| segment codes | every coded segment with its own number of bits, encoded by RaBitQ-Library's grid encoder | one-bit planes: later stages; other planes: refinement |
| lead planes | the leading segment with `L` bits. For `L = 1` this is the first plane of its segment code and costs nothing extra | stage 0 |
| tail sketch | all other coded segments together, after one joint rotation, with `M` bits | stage 0 |

**The sketch.** The first `4M` coordinates of the rotated tail are cut into groups of 16, and 4 bits store the index of the largest coordinate of a group. The code word is $`e_j-\frac1{16}\mathbf 1`$, the vertex of a simplex. It costs the same bytes as 4 sign bits and is scanned by the same kernel, but its variance constant is 1.202 instead of 1.571. A tail with fewer than 16 coordinates per lookup can use groups of 8 with the signed largest coordinate instead (a cross-polytope, 1.258): `tc<M>z2.5` in the long form of an arm, `sketch_kind = 1` in C++. The form `era:…` always uses the simplex code and rejects such an `M`. No run needed the other code.

**The layout.** Vectors are packed in blocks of 32, stage by stage: everything that stage 0 needs from consecutive blocks is one contiguous stream. For MSMARCO-10M at budget B4 (plan `192x8-384x5-256x2-192x0`, `L = 1`, `M = 64`):

| bytes per vector | ERA | base variant |
|---|---:|---:|
| **stage 0** | **48** | **48** |
| – planes of the leading segment | 24 | 24 |
| – their factors | 6 (fp16) | 12 (fp32) |
| – sketch and its factors | 8 + 6 | |
| – energies of unread and dropped dimensions | 4 | 12 |
| stage 1 (384 dimensions, one bit) | 58 | 60 |
| stage 2 (256 dimensions, one bit) | 38 | 44 |
| record: other bit planes, factors, id | 420 | 420 |
| **total** | **564** | **572** |

SAQ needs 572 bytes with the same plan. Note the first row: stage 0 of ERA is as large as that of the base variant, but it carries an estimate of *all* coded dimensions instead of an estimate of 192 dimensions and norms for the rest. With the TREC queries of this dataset (k = 10, 384 clusters probed), it skips 95.5% of the blocks instead of 46.7%.

`python3 scripts/model/layout.py <plan>` computes the bytes of every layout from the plan alone, and `--check` compares those of ERA and the base variant with 520 result files.

## 3. What a query reads

1. **Per query:** project the query (only the rows of coded segments), rotate every segment, build one table of 16 entries per 4 bits for every segment and one for the sketch, find the nearest clusters.
2. **Stage 0, every block:** scan the lead planes and the sketch, turn both sums into estimates, add the two *variances* of the errors, and compare `estimate - sqrt(variance)` with the k-th distance. No statistic of the dataset enters. The coefficients are the same for all datasets: `z = 1.9` for planes (the constant of RaBitQ), `z_T = 2.5` for the sketch.
3. **Stage s, surviving blocks:** read the one-bit plane of the next segment, which replaces its Cauchy–Schwarz bound, and test again.
4. **Refinement, surviving vectors:** replace the one-bit estimates by those of the full codes, one segment after the other, and stop as soon as the bound exceeds the k-th distance.

With `L >= 2`, stage 0 reads all planes with *one* lookup table and weights the sums by powers of two (`scan_planes` in [`fastscan_inline.hpp`](../methods/era/fastscan_inline.hpp)), so more planes cost lookups but no further tables.

The **base variant** is the same class with `Filter::kBase`: stage 0 reads one bit of the leading segment, stage s one bit of segment s, and the margins of the segments are added instead of their variances. Codes, layout, kernels, query projection and refinement are shared, so a comparison of the two isolates the first pass. (ERA also stores the factors of the first pass in 16 instead of 32 bits; the ablation shows this step separately.)

## 4. Choosing L and M

[`scripts/model/design_rule.py`](../scripts/model/design_rule.py) measures two numbers on tuning queries, the scales of the lead and of the tail, and computes the interval of sketch sizes that are optimal for `L` lead planes. [`scripts/model/sketch_candidates.py`](../scripts/model/sketch_candidates.py) turns it into at most three sizes per `L` that fit the memory budget. The final choice is made by timing these few candidates on tuning queries ([PROTOCOL.md](PROTOCOL.md)). Typical results: one plane with a 64-bit sketch on MSMARCO-10M, three planes with 96 bits on GIST, and no sketch at several budgets of the 1M datasets, where a query scans few vectors.

## 5. The files

| file | content |
|---|---|
| [`methods/era/era_index.hpp`](../methods/era/era_index.hpp) | the index: build, layout, the multi-stage search |
| [`methods/era/sketch.hpp`](../methods/era/sketch.hpp) | the three sketch codes: encoder and query table |
| [`methods/era/fastscan_inline.hpp`](../methods/era/fastscan_inline.hpp) | AVX-512 kernels, among them the scan of L planes with one table |
| [`methods/era/segment_index.hpp`](../methods/era/segment_index.hpp) | the code of one segment, encoded and refined by RaBitQ-Library |
| [`methods/era/plan.hpp`](../methods/era/plan.hpp) | the plan syntax and the encoder of the lead planes |
| [`methods/era/query_projection.hpp`](../methods/era/query_projection.hpp) | the PCA of a query with fp16 and int8 rows |
| [`methods/era/spill_buffer.hpp`](../methods/era/spill_buffer.hpp) | temporary files for the projected base and the segment being encoded at 10M scale |
| [`methods/era/era_arm.hpp`](../methods/era/era_arm.hpp) | ERA and the base variant as arms of the benchmark |
| [`methods/rabitqlib`](../methods/rabitqlib), [`methods/baselines`](../methods/baselines), [`methods/saq`](../methods/saq), [`methods/e8q`](../methods/e8q) | the arms of the other methods |
| [`common/`](../common) | datasets, the interleaved timing of one thread and of many threads |
| [`experiments/ann_interleaved.cpp`](../experiments/ann_interleaved.cpp) | the benchmark program |
| [`tests/test_era.cpp`](../tests/test_era.cpp) | tests of the kernels, the encoders and the index on synthetic data |

`tests/test_era.cpp` checks among other things that the SIMD scans equal scalar code, that a single segment returns the neighbors of RaBitQ-Library's own index, that the sketch changes no result when the bounds are too wide to prune, and that the build through a spill file gives the same neighbors.

## 6. Arms of the benchmark

`build/ann_interleaved` builds any number of methods ("arms") in one process and times them in turns. An arm is written `tag=method:options`; the tag names its CSV file.

| arm | method |
|---|---|
| `era:<plan>:<L>:<M>[:<flags>]` | ERA with `L` = 1 to 6 lead planes and an `M`-bit sketch (`M = 0`: no sketch) |
| `base:<plan>[:<flags>]` | the base variant |
| `lib:<bits>` | RaBitQ-Library (Extended RaBitQ), its own IVF index and search |
| `saq:<B>[:caq][:m<x>][:nopca]` | SAQ at `B` bits per dimension with multiplier `x`; `caq`: without segmentation; `nopca`: query PCA not timed, as in SAQ's own benchmark |
| `e8q:<b>[:e<16\|32\|64>]` | E8Q with `b` = 4 to 8 bits per 8 dimensions, ranked by its estimated distances; `e`: entries of its lookup tables at 8 bits |
| `faiss_pqfs:<B>`, `faiss_opqfs:<B>` | Faiss IVF-PQ FastScan without and with OPQ |
| `lvq:<4\|8>` | LVQ, our implementation |

A plan lists the segments in PCA order as `<dimensions>x<bits per dimension>`, with 0 bits for dropped dimensions: `192x8-384x5-256x2-192x0`. The flags of ERA (default `csr8h`):

| flag | meaning |
|---|---|
| `c`, `s`, `r` | prefetch the next cluster, the next stage, the records of survivors. Good for one query thread, omitted with 16 threads |
| `8` | int8 rows of the query projection for segments of at most 4 bits |
| `h` | first-pass factors in fp16 (6 bytes less per vector for every coded segment and for the sketch) |
| `i` | no PCA |
| `n` | query projection outside the timed region |

The arm files in [`logs/`](../logs) use the long form `seg2x:<flags>:<plan>:<mode>:<sketch>`, which gives access to every step of the ablation and is explained in [`era_arm.hpp`](../methods/era/era_arm.hpp). The options of the program are listed at the top of [`ann_interleaved.cpp`](../experiments/ann_interleaved.cpp). With `ERA_STATS=1` and `ERA_PROF=1`, the index prints how many blocks each stage skipped and the cycles of every part of a query (with one query thread only).

## 7. Calling the index from C++

```cpp
#include "methods/era/era_index.hpp"

era::EraOptions options;
options.lead_planes = 1;          // L.  For L >= 2 also: options.filter = era::Filter::kPrefix
options.sketch_bits = 64;         // M
options.half_factors = true;      // first-pass factors in fp16

era::EraIndex index(D, nlist, options);
index.set_pca(A, mean);           // D x D matrix (rows by decreasing variance) and mean, std::vector<float>
index.set_flags(era::EraIndex::kPrefetchCluster | era::EraIndex::kPrefetchStage |
                era::EraIndex::kPrefetchRecord | era::EraIndex::kMixedProjection);
index.build(base, n, centroids, labels, "192x8-384x5-256x2-192x0", /*seed=*/42, /*threads=*/20);

std::vector<uint32_t> ids(k);
era::SearchCounters counters;     // vectors scanned and refined; may be nullptr
index.search(query, k, nprobe, ids.data(), &counters);
```

`base` holds `n x D` floats, `centroids` `nlist x D` floats and `labels` the cluster of every vector. Distances are squared Euclidean distances; for cosine similarity, normalize the vectors first. An index can be searched by several threads at the same time. The code needs AVX-512 (F, BW, DQ, VL, VNNI) and F16C, and a program that uses it links RaBitQ-Library (`rabitqlib::index`) and OpenMP, as `era_executable` in [`CMakeLists.txt`](../CMakeLists.txt) does.

## 8. Implementation details that affect speed

These choices are part of every measurement. The first group serves all methods alike, the second belongs to ERA and the base variant, the third is what the measurements do *not* do.

**The same for every method**

- All arms of a comparison share centroids, assignments and the process. Large allocations are backed by transparent huge pages (`GLIBC_TUNABLES=glibc.malloc.hugetlb=1`), and every C++ allocation of 256 bytes or more is aligned to 64 bytes. Without this alignment, the routing table of 16 MB starts at an arbitrary offset, every 64-byte load crosses a cache line, and identical code differed by up to 15% in the fixed cost of a query.
- Every index is built two to five times (once in the tuning runs on MSMARCO-10M and in the runs that only count blocks and cycles), and the instance with the lowest latency at `nprobe = 1` is kept.
- RaBitQ-Library, SAQ, E8Q and Faiss run their own search code, unmodified. SAQ and E8Q are compiled with their own flags into separate shared libraries.

**ERA and the base variant**

- The query projection reads an interleaved matrix as one stream and uses int8 rows for segments of at most 4 bits, whose quantization error is ten times larger than the 1% error of these rows. Dropped dimensions are not projected: their energy follows from the distance to the centroid.
- First-pass factors in fp16 are rounded so that the bound stays valid. The base variant keeps fp32 factors; the step `+fp16 factors` of the ablation shows the effect.
- Codes of a stage, records and ids each lie in one arena aligned to 2 MB.
- A block is tested without a square root: `(estimate - d_k)^2 < variance`.

**Not covered by the error bound**

- Rotations are the fast pseudo-random rotations of RaBitQ-Library, not Haar rotations.
- The rounding of the query's lookup tables to 8 bits (16 bits for segments of 4 bits and more) is not part of the bound. The calibration of the sketch on real data is measured in Exp-3.
