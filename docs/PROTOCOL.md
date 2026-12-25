# Experimental protocol

How the methods are compared, what was decided before the results were read, and what was changed on the way.

1. [Comparison at equal memory](#1-comparison-at-equal-memory)
2. [Baselines](#2-baselines)
3. [Timing](#3-timing)
4. [Selection of parameters](#4-selection-of-parameters)
5. [From result files to ratios](#5-from-result-files-to-ratios)
6. [How well do the measurements repeat?](#6-how-well-do-the-measurements-repeat)
7. [What to know when reading the numbers](#7-what-to-know-when-reading-the-numbers)
8. [History of the protocol](#8-history-of-the-protocol)

## 1. Comparison at equal memory

- **Memory** is the number of bytes per vector that an index stores for codes, factors and the id, counted alike for every method. Centroids, rotation matrices and the padding of the last block of a cluster are left out for all.
- **Budgets.** B2 to B5 are the bytes of SAQ's index at 2 to 5 bits per dimension. A method takes part at a budget only if it needs *at most* as many bytes; there is no tolerance. On MSMARCO-10M:

  | budget | SAQ | ERA | CAQ | RaBitQ-Library |
  |---|---:|---:|---:|---:|
  | B2 | 300 | 298 | 276 | 280 |
  | B3 | 444 | 436 | 404 | 408 |
  | B4 | 572 | 564 | 532 | 536 |
  | B5 | 708 | 706 | 660 | 664 |

- **Unused bytes in SAQ's index.** The index of SAQ's official code holds 16 bytes of factors per segment. Its search never reads two of these factors (`ip_cent_oa` and `error`, 8 bytes), and in a segment without bits it reads only the norm (4 bytes). All of them count as memory like every stored byte, because the speed of SAQ was measured with this index. Without the two factors, SAQ would need 276, 412, 540 and 668 bytes on MSMARCO-10M, and ERA would exceed these sizes by 4% to 8%. The SAQ paper lists smaller sizes, too: 2,671 MB at 2 bits and 5,114 MB at 4 bits for 10M vectors (Table 6), that is 280 and 536 bytes per vector, including data of constant size (1 MB = 2^20 bytes there).
- **One configuration per method and budget:** the widest code that fits, for ERA and SAQ the one selected on tuning queries. The opposite rule, which lets RaBitQ-Library and CAQ use at every recall level the fastest of *all* their codes within the budget and gives ERA no such choice, changes no mean ratio on the TREC queries of MSMARCO-10M (1.75x and 1.97x with one thread, 2.43x and 2.72x with 16). On the held-out passages (one thread), the ratio over RaBitQ-Library changes from 1.19x to 1.18x and the one over CAQ from 1.66x to 1.64x. Both versions are in the logs (`10m/summary.md`, `10m/summary_fastest_baselines.md`).
- **E8Q has no code above one bit per dimension**, so its widest code is its configuration at every budget: 144 bytes on MSMARCO, 136 on GIST, 208 on OpenAI-1536, 48 on DEEP-256 and 32 on DEEP-96. This is about half of B2 on the first three. ERA was not run with so few bytes, so nothing is claimed for budgets below B2.
- GIST has no results at B3, because SAQ's `create_index` fails there, and DEEP-256 has none at B2 and B3, where SAQ's plan codes a single segment.

## 2. Baselines

All methods share the 4,096 centroids and the assignment of every vector, so the comparison is about codes and scans only.

| method | code | modified? |
|---|---|---|
| SAQ, CAQ | official code, commit `2163ebc`, own index builder, own PCA script (for MSMARCO-10M and its prefixes the same computation in chunks, [`pca_stream.py`](../methods/saq/pca_stream.py)), own compiler flags | no |
| Extended RaBitQ | official RaBitQ-Library, commit `9121a79`, own IVF index and search | no |
| E8Q | official code, version 1.0.0, commit `489d6a8`, own encoder, own index format and search, own compiler flags | no |
| PQ-FS, OPQ-FS | Faiss 1.15.0, `IndexIVFPQFastScan` of the released package | no |
| LVQ | our implementation with AVX-512, because the library of its authors is now closed source | |

`scripts/setup/get_third_party.sh` compares all 1,028 files of RaBitQ-Library with the pinned commit, `get_e8q.sh` all 396 files of E8Q. SAQ's query projection is checked against SAQ's own output when an index is loaded.

**E8Q without raw vectors.** By default, E8Q re-ranks its candidates with the raw vectors. These take 4,096 bytes per vector on MSMARCO, more than any budget, and no other method keeps them. E8Q therefore runs with its own search without re-ranking (`search_estimate_only`), a variant that its paper also reports (Figure 5(a)). Its `build` function stores the raw vectors in the index. The arm writes the same index without them, in E8Q's own file format, and loads it with E8Q's `load`. On the four 1M datasets and DEEP-96, `test_e8q` found this index equal to that of `build` byte for byte, apart from the raw vectors, and the ids and distances of all searches equal bit for bit.

**The kernel of E8Q.** Our processors lack AVX-512 VBMI, which some of E8Q's kernels need, so E8Q selects its AVX2 kernel. It scans codes of equal length at 0.87x to 1.07x the QPS of RaBitQ-Library, which uses AVX-512. The VBMI kernels were not measured. They would leave the codes unchanged, and the recall up to the rounding of the lookup tables.

SAQ offers one free parameter for queries, the multiplier of its variance bound. We tune it for every dataset and budget with the same rule as our own parameters. Table 8 of the paper and [RESULTS.md](RESULTS.md#saq-with-every-multiplier) show every value of the grid, so that the outcome does not hinge on the choice.

## 3. Timing

- **One process, interleaved.** All methods of a comparison live in one process. For every value of nprobe, each method gets an untimed warm-up pass, then three rounds follow in which every method answers all queries once, and the order rotates from round to round. QPS is the number of queries divided by the median time of a round. Drifts of the clock rate or of the background load hit all methods alike.
- **E8Q was added last and has processes of its own**, each together with ERA: at every budget on the 1M datasets and DEEP-96, at B2 on MSMARCO-10M and its prefixes. Ratios between the two come from these processes. The recall of ERA in them is that of the main runs at every nprobe, its QPS 0.98 to 1.06 times as high (`logs/e8q/summary.md`, table 4).
- **One query thread** is pinned to one core, and all memory that a query touches lies on the NUMA node of this core. **16 query threads** are pinned to 16 physical cores of one node and answer batches of 32 queries.
- **Everything that depends on the query is timed**, including its PCA and its rotations. SAQ's own benchmark does the PCA before the timer starts; the arms `saqn` and `oursn` on the held-out passages show this variant for both methods.
- **Placement trials.** Copies of the same index differ in the fixed cost of a query, depending on the physical pages that its routing table gets: of 691 indexes, the slowest copy is more than 10% slower than the fastest for 15%, and more than 15% for 6%. Every index is therefore built several times, and the copy with the lowest latency at nprobe = 1 is kept: three times on the 1M datasets, DEEP-96 and the prefixes of MSMARCO (five times on OpenAI-1536), twice on MSMARCO-10M; in the tuning runs of the prefixes twice and of MSMARCO-10M once. The runs that only count blocks and cycles build it once, too. Huge pages and the alignment of large allocations are the same for all methods ([METHOD.md](METHOD.md#8-implementation-details-that-affect-speed)).

## 4. Selection of parameters

**Tuning queries and report queries are disjoint.** Tuning uses queries 0 to 499 of every set. The report uses the others: 500 to 999 on the 1M datasets and for the held-out passages, 500 to 1676 for the TREC queries of MSMARCO, 1000 to 1499 for DEEP-96.

**What is tuned.** For SAQ, the multiplier `m` in {2, 3, 4, 6, 8, 12}; if 12, the edge of the grid, wins, 16 and 24 are added. For ERA, the number `L` of lead planes and the size `M` of the sketch, among the few candidates that the design rule derives from the data and that fit SAQ's memory. The coefficients of the bounds are constants: `z = 1.9` as in RaBitQ, and `z_T = 2.5`, set once on the tuning queries of three 1M datasets.

E8Q offers three lengths of its lookup tables (16, 32 or 64 entries) for the same codes. The fastest on the tuning queries is used: 16 entries on all five datasets where it was tuned, and the larger MSMARCO sets take over the choice of MSMARCO-1M ([`select_e8q.py`](../scripts/analysis/select_e8q.py)).

**One rule for SAQ and ERA** ([`select_params.py`](../scripts/analysis/select_params.py)):

1. A candidate that needs more memory than SAQ is dropped.
2. A candidate whose highest recall over the nprobe sweep is more than 0.005 below that of the best candidate, at k = 10 or k = 100, is dropped. Speed must not be bought with reachable recall.
3. Of the rest, the one with the largest geometric mean of the QPS at recall 0.8, 0.85, 0.9 and 0.95, over both k, is chosen. A level counts only if every remaining candidate reaches it.

`python3 scripts/analysis/check_selection.py` applies the rules to the logged tuning runs again: 41 budgets and five choices for E8Q, none differs.

## 5. From result files to ratios

The curve of a method is the Pareto frontier of its (recall, QPS) points over the nprobe sweep. The QPS at a recall level is interpolated on it, linearly in log QPS between neighboring points. A ratio is formed where both methods reach the level; "cell" means one budget, one k and one recall level of 0.8, 0.85, 0.9, 0.95, 0.97. Summary ratios are geometric means over cells, always given with their range. Levels that only one method reaches do not enter: on the TREC queries of MSMARCO-10M, this leaves out cells in which ERA reaches the recall and RaBitQ-Library or CAQ does not.

## 6. How well do the measurements repeat?

The selected configurations were measured in several separate processes (report, ablation, multiplier and E8Q runs). `python3 scripts/analysis/repeatability.py` compares them:

- 116 arms in two or more processes, 501 recall levels: the largest QPS exceeds the smallest by 0.9% in the median, by less than 3.9% in 95% of the cases and by 7.2% at most.
- Three rounds inside a process: the slowest exceeds the fastest by 0.2% in the median and by less than 1.3% in 95% of 13,108 measurements.

Differences of a few percent between two methods should therefore not be read as a ranking. The speedups on MSMARCO-10M with TREC queries are 1.30x or more over SAQ in every cell.

## 7. What to know when reading the numbers

- **ERA stores SAQ's segments.** It uses SAQ's PCA and SAQ's segment plan at the same budget, with the codes of RaBitQ-Library, so that the comparison isolates the way the codes are read. Two exceptions: on GIST at B4 and B5, SAQ gives the leading segment 11 bits per dimension and ERA 9, the maximum of RaBitQ-Library; DEEP-96 has a single segment.
- **The base variant** is the reference for the first pass alone: the same engine, the same codes, a uniform one-bit first pass. SAQ and ERA differ in more than the first pass (kernels, layout, encoder); the comparison with the base variant does not.
- **ERA's query projection** uses int8 rows for coarse segments. SAQ's search expects projected queries; the benchmark computes them with a dense matrix product in fp32, as SAQ's own script does. The base variant shares the projection of ERA.
- **Build times** start from the given centroids and assignment and, for ERA, from the PCA matrix and the segment plan. SAQ and CAQ load the indexes that their own builder wrote before, so their build time is recorded as `NA`.
- **OPQ-FS** rotates the query with the BLAS library of the Faiss package, which ran on several threads in the logged runs, although one was intended. On a small rotation, the threads cost more than they save: at B2 and nprobe = 1, a query took 0.25 ms instead of 0.18 ms on DEEP-256 and 0.13 ms instead of 0.07 ms on DEEP-96; on GIST, OpenAI-1536 and MSMARCO-1M, the times differ by less than 5% on average, in either direction (the first copy of the index was timed with one thread, the others with several). On DEEP-256, the loss grows with nprobe: at B4, OPQ-FS took 0.07 to 0.40 ms longer than PQ-FS at equal nprobe, although both scan codes of the same size and the rotation takes 0.01 ms with one thread. So the curve of OPQ-FS on DEEP-256 in Figure 8 is too low: with one thread, it would be about 1.2 to 1.3 times as high (estimated from the time of PQ-FS plus 0.01 ms). The same estimate with the rotation times of the other datasets (0.08 ms on MSMARCO-1M, 0.23 ms on GIST, 0.70 ms on OpenAI-1536) gives 1.0 to 1.35 times on MSMARCO-1M, with a median along the recall axis of about 1.2 for k = 10 and 1.3 for k = 100, and a curve within 10% of the present one on GIST and OpenAI-1536. ERA stays faster at every recall level of the figure. On DEEP-96, OPQ-FS does not reach the recall range of the figure. The paper quotes no number of OPQ-FS. The code now sets one thread for every query.
- **What the paper does not show:** the number of bits that SAQ reads per vector was not measured, although its code can count them (`QueryRuntimeMetrics`): our arm does not read these counters; ERA was not tested with a statistical bound in place of the sketch; all runs used one machine type.
- **The numbers belong to the code that was measured.** The code in this repository is a cleaned version of it. With the original centroids and PCA files, it reproduces the recall, the bytes and the counters of scanned and refined vectors of the logs exactly: at all 432 points compared on GIST, OpenAI-1536, DEEP-256, DEEP-96 and MSMARCO-1M, and at all 240 points on MSMARCO-10M with TREC queries (ERA and the base variant at the four budgets).

## 8. History of the protocol

MSMARCO-10M, the main experiment, ran under the final rule from the start; the only addition is that of 2026-12-07. The logs of its tuning print budgets that are 1 to 2 bytes larger than those of section 1 (301.5 instead of 300 at B2). They were computed from the size of SAQ's index file, and a part of what the definition of memory leaves out (padding, rotation matrices, centroids of a segment without bits) remained in them. With the values of section 1, the candidates are the same. The 1M datasets had been run under earlier versions of the protocol. Those results were discarded, and every QPS of the paper on these datasets comes from runs under the final rule: the rerun of 2026-12-08, the multiplier runs of 2026-12-09 (Table 8) and, for E8Q, those of 2026-12-22.

| date | change |
|---|---|
| 2026-11-27 | A tuning candidate that reaches none of the four recall levels is dropped first. |
| 2026-12-05 | The coefficient of the sketch is fixed to 2.5 for all datasets instead of being tuned, because the rule cannot see a loss of recall above 0.95. |
| 2026-12-06 | Step 2 of the rule (the recall ceiling) is introduced for both methods. Without it, SAQ had been tuned to multipliers that cap its recall. The memory budget becomes strict. |
| 2026-12-07 | On the held-out passages of MSMARCO-10M, SAQ chose m = 12, the edge of the grid. The rule to extend the grid by 16 and 24 in this case was set before any report query of this set was read; it adds candidates for SAQ only. The choice changed at B2, B3 and B5, and all methods were run again at these budgets (`10m/ho/final_edge`). On the report queries with one thread, SAQ is 2% slower and ERA 1% faster in these runs than in the first ones, where SAQ has m = 12 (`10m/ho/final`). The mean speedup over SAQ is 1.35x instead of 1.32x; with 16 threads, it is 1.62x in both cases. |
| 2026-12-08 | The 1M datasets were run again under the strict budget. DEEP-96 at B2: no candidate reaches a recall of 0.8, and the selection script stopped with an error; the fallback (highest recall, then QPS) was added, and this budget has no entry at the reported levels. DEEP-256: a candidate with a 32-bit sketch had been missing from the list by mistake; the tuning was repeated with it, and the choice did not change. |
| 2026-12-22 | E8Q was added; the second version of its paper appeared on 2026-12-07. Its setting, its one configuration, the arms and all settings of the runs were fixed before the first run. The rule to repeat a process once if the QPS of ERA in it differs by more than 5% in the geometric mean from the main run was fixed before most datasets had run. It applied to one process, MSMARCO-10M with TREC queries and 16 query threads, where ERA was 8% slower at k = 10; in the repetition, the difference was 0.7%. Both are in the logs, and the paper quotes no number from them. |
