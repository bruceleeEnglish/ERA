# Results

This page is generated from the files in [`logs/`](../logs) by `python3 scripts/analysis/make_results.py`; no measured number in its tables and figures is typed by hand.
`scripts/analysis/text_numbers.py` prints almost every further measured number that the text of the paper quotes, one block per experiment.

How to read it:

- **Budgets.** B2 to B5 are the bytes per vector of SAQ's index at 2 to 5 bits per dimension. A method is compared at a budget only if it needs at most as many bytes, and it runs with one configuration per budget, the widest that fits.
- **Equal recall.** A ratio compares the QPS at the same recall, interpolated on the QPS-recall curves. The levels are 0.8, 0.85, 0.9, 0.95 and 0.97, where both methods reach them.
- **Lib.** is the official [RaBitQ-Library](https://github.com/VectorDB-NTU/RaBitQ-Library) (Extended RaBitQ). SAQ and CAQ are the [official code of SAQ](https://github.com/howarlii/SAQ). Both are unmodified.
- The parameters of SAQ and ERA were selected with one rule on tuning queries, and all values of QPS and recall come from other queries. The protocol is in [PROTOCOL.md](PROTOCOL.md).

## MSMARCO-10M

10M passage embeddings of 1,024 dimensions and the queries of the TREC Deep Learning tracks (Exp-9).

| MSMARCO-10M, TREC queries, equal memory budget and recall | SAQ | CAQ | RaBitQ-Library |
|---|---|---|---|
| 1 query thread: QPS of ERA over | **1.40x** (1.30 to 1.63) | **1.97x** (1.21 to 4.79) | **1.75x** (1.03 to 4.55) |
| 16 query threads: QPS of ERA over | **1.55x** (1.37 to 1.94) | **2.72x** (1.45 to 7.90) | **2.43x** (1.11 to 8.38) |

Geometric means over all budgets, k = 10 and 100, and recall levels; ranges in brackets.

![QPS against recall on MSMARCO-10M with TREC queries, one query thread, budgets B2 to B5](figures/fig_qps_recall_10m_rq.png)

Speedup per budget (Table 7):

| budget (bytes, ERA / SAQ) | over SAQ<br>1 thread, k=10 | over SAQ<br>1 thread, k=100 | over RaBitQ-Library<br>1 thread, k=10 | over RaBitQ-Library<br>1 thread, k=100 | over SAQ<br>16 threads, k=10 | over SAQ<br>16 threads, k=100 | over RaBitQ-Library<br>16 threads, k=10 | over RaBitQ-Library<br>16 threads, k=100 |
|---|---|---|---|---|---|---|---|---|
| B2 (298 / 300) | 1.41x | 1.40x | 2.99x | 1.74x | 1.53x | 1.41x | 5.76x | 2.72x |
| B3 (436 / 444) | 1.47x | 1.37x | 2.07x | 1.45x | 1.76x | 1.47x | 3.49x | 1.99x |
| B4 (564 / 572) | 1.36x | 1.36x | 2.05x | 1.54x | 1.58x | 1.47x | 2.93x | 1.86x |
| B5 (706 / 708) | 1.42x | 1.39x | 1.63x | 1.48x | 1.67x | 1.51x | 2.24x | 1.71x |
| **all budgets and k** | **1.40x** | (1.30 to 1.63) | **1.75x** | (1.03 to 4.55) | **1.55x** | (1.37 to 1.94) | **2.43x** | (1.11 to 8.38) |

## Where the speedup comes from

The base variant is the engine of ERA with the usual one-bit first pass. It reads the same segment codes and shares all code outside the first pass.
Counters and cycles on MSMARCO-10M at k = 10 and nprobe = 384 (Exp-8, Table 5):

| B | blocks skipped at stage 0 (%): base | ERA | code bits read per vector: base | ERA | refined vectors per query: base | ERA | first pass (10^6 cycles per query): base | ERA |
|---|---|---|---|---|---|---|---|---|
| B2 | 23.7 | **91.9** | 470 | **228** | 680 | **402** | 22.9 | **14.0** |
| B3 | 49.1 | **95.8** | 389 | **273** | 643 | **380** | 27.6 | **16.1** |
| B4 | 46.7 | **95.5** | 400 | **276** | 637 | **378** | 28.7 | **16.1** |
| B5 | 16.8 | **95.0** | 383 | **252** | 876 | **399** | 27.5 | **16.1** |

Ablation on MSMARCO-10M at recall 0.9 (Exp-7): every step adds one component, in one process.

![Ablation on MSMARCO-10M](figures/fig_ladder10m.png)

Ablation on the 1M datasets at recall 0.95 (Exp-6):

![Ablation on the 1M datasets](figures/fig_ladder.png)

QPS relative to the base variant, all steps and recall levels:

| dataset | B | k | recall | base | +pooled bound | +lead planes | +tail sketch | +simplex code | +fp16 factors = ERA |
|---|---|---|---|---|---|---|---|---|---|
| GIST | B4 | 10 | 0.9 | 1.00 | 1.04 | 1.12 | 1.18 | 1.19 | 1.24 |
| GIST | B4 | 10 | 0.95 | 1.00 | 1.05 | 1.14 | 1.27 | 1.29 | 1.36 |
| GIST | B4 | 10 | 0.97 | 1.00 | 1.04 | 1.15 | 1.33 | 1.37 | 1.45 |
| GIST | B4 | 100 | 0.9 | 1.00 | 1.06 | 1.18 | 1.19 | 1.20 | 1.26 |
| GIST | B4 | 100 | 0.95 | 1.00 | 1.06 | 1.20 | 1.25 | 1.27 | 1.35 |
| GIST | B4 | 100 | 0.97 | 1.00 | 1.05 | 1.21 | 1.30 | 1.33 | 1.42 |
| OpenAI-1536 | B3 | 10 | 0.9 | 1.00 | 1.01 | n/a | 1.05 | 1.07 | 1.10 |
| OpenAI-1536 | B3 | 10 | 0.95 | 1.00 | 1.00 | n/a | 1.19 | 1.23 | 1.29 |
| OpenAI-1536 | B3 | 100 | 0.9 | 1.00 | 1.03 | n/a | 1.02 | 1.06 | 1.07 |
| OpenAI-1536 | B3 | 100 | 0.95 | 1.00 | 1.03 | n/a | 1.11 | 1.19 | 1.25 |
| DEEP-256 | B5 | 10 | 0.9 | 1.00 | 1.02 | n/a | n/a | n/a | 1.04 |
| DEEP-256 | B5 | 10 | 0.95 | 1.00 | 1.01 | n/a | n/a | n/a | 1.05 |
| DEEP-256 | B5 | 10 | 0.97 | 1.00 | 0.97 | n/a | n/a | n/a | 1.05 |
| DEEP-256 | B5 | 100 | 0.9 | 1.00 | 1.03 | n/a | n/a | n/a | 1.05 |
| DEEP-256 | B5 | 100 | 0.95 | 1.00 | 1.04 | n/a | n/a | n/a | 1.06 |
| DEEP-256 | B5 | 100 | 0.97 | 1.00 | 1.03 | n/a | n/a | n/a | 1.08 |
| MSMARCO-1M | B4 | 10 | 0.9 | 1.00 | 1.00 | n/a | 1.01 | 1.00 | 1.01 |
| MSMARCO-1M | B4 | 10 | 0.95 | 1.00 | 1.00 | n/a | 1.02 | 1.02 | 1.02 |
| MSMARCO-1M | B4 | 10 | 0.97 | 1.00 | 1.00 | n/a | 1.04 | 1.04 | 1.04 |
| MSMARCO-1M | B4 | 100 | 0.9 | 1.00 | 1.02 | n/a | 1.02 | 1.02 | 1.02 |
| MSMARCO-1M | B4 | 100 | 0.95 | 1.00 | 1.02 | n/a | 1.06 | 1.06 | 1.07 |
| MSMARCO-1M | B4 | 100 | 0.97 | 1.00 | 1.02 | n/a | 1.13 | 1.14 | 1.15 |
| MSMARCO-10M | B2 | 10 | 0.9 | 1.00 | 1.01 | n/a | 1.30 | 1.35 | 1.58 |
| MSMARCO-10M | B2 | 100 | 0.9 | 1.00 | 1.02 | n/a | 1.12 | 1.19 | 1.35 |
| MSMARCO-10M | B3 | 10 | 0.9 | 1.00 | 1.00 | n/a | 1.23 | 1.29 | 1.47 |
| MSMARCO-10M | B3 | 10 | 0.95 | 1.00 | 0.99 | n/a | 1.25 | 1.32 | 1.53 |
| MSMARCO-10M | B3 | 100 | 0.9 | 1.00 | 1.02 | n/a | 1.16 | 1.23 | 1.40 |
| MSMARCO-10M | B3 | 100 | 0.95 | 1.00 | 1.00 | n/a | 1.24 | 1.34 | 1.57 |
| MSMARCO-10M | B4 | 10 | 0.9 | 1.00 | 1.01 | n/a | 1.24 | 1.28 | 1.49 |
| MSMARCO-10M | B4 | 10 | 0.95 | 1.00 | 0.99 | n/a | 1.30 | 1.33 | 1.59 |
| MSMARCO-10M | B4 | 100 | 0.9 | 1.00 | 1.03 | n/a | 1.16 | 1.21 | 1.40 |
| MSMARCO-10M | B4 | 100 | 0.95 | 1.00 | 1.00 | n/a | 1.25 | 1.32 | 1.56 |
| MSMARCO-10M | B4 | 100 | 0.97 | 1.00 | 1.00 | n/a | 1.30 | 1.37 | 1.65 |
| MSMARCO-10M | B5 | 10 | 0.9 | 1.00 | 1.03 | n/a | 1.20 | 1.26 | 1.42 |
| MSMARCO-10M | B5 | 10 | 0.95 | 1.00 | 1.02 | n/a | 1.31 | 1.37 | 1.60 |
| MSMARCO-10M | B5 | 10 | 0.97 | 1.00 | 0.99 | n/a | 1.28 | 1.35 | 1.56 |
| MSMARCO-10M | B5 | 100 | 0.9 | 1.00 | 1.07 | n/a | 1.14 | 1.20 | 1.38 |
| MSMARCO-10M | B5 | 100 | 0.95 | 1.00 | 1.04 | n/a | 1.21 | 1.29 | 1.51 |
| MSMARCO-10M | B5 | 100 | 0.97 | 1.00 | 1.02 | n/a | 1.25 | 1.33 | 1.56 |

## Growing data

QPS at equal recall on the first n vectors of the same corpus with the same queries, one thread (Exp-10, Table 6). `<x`: the method does not reach the recall within its nprobe sweep, and x is its QPS at the largest nprobe.

| n | B | ERA<br>k=10, 0.9 | SAQ<br>k=10, 0.9 | Lib.<br>k=10, 0.9 | CAQ<br>k=10, 0.9 | ERA<br>k=10, 0.95 | SAQ<br>k=10, 0.95 | Lib.<br>k=10, 0.95 | CAQ<br>k=10, 0.95 | ERA<br>k=100, 0.9 | SAQ<br>k=100, 0.9 | Lib.<br>k=100, 0.9 | CAQ<br>k=100, 0.9 | ERA<br>k=100, 0.95 | SAQ<br>k=100, 0.95 | Lib.<br>k=100, 0.95 | CAQ<br>k=100, 0.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.25M | B2 | **638** | 319 | <162 | <107 | <302 | <133 | <162 | <107 | **622** | 368 | <160 | <105 | <247 | <118 | <160 | <105 |
| 1.25M | B3 | **897** | 521 | 435 | 246 | **369** | 149 | <161 | <108 | **698** | 430 | 551 | 344 | **384** | 199 | <161 | <106 |
| 1.25M | B4 | **929** | 600 | 672 | 431 | **520** | 272 | 162 | <107 | **692** | 450 | 597 | 405 | **429** | 235 | 238 | 153 |
| 1.25M | B5 | **910** | 603 | 783 | 505 | **561** | 303 | 334 | 195 | **645** | 435 | 634 | 439 | **406** | 237 | 324 | 216 |
| 2.5M | B2 | **483** | 273 | <93 | <72 | <189 | <95 | <93 | <72 | **464** | 287 | <92 | <71 | <157 | <84 | <92 | <71 |
| 2.5M | B3 | **729** | 449 | 305 | 235 | **255** | 110 | <93 | <73 | **544** | 362 | 364 | 266 | **246** | 144 | <92 | <73 |
| 2.5M | B4 | **757** | 479 | 489 | 350 | **358** | 195 | 103 | <72 | **537** | 356 | 420 | 332 | **282** | 170 | 134 | 106 |
| 2.5M | B5 | **753** | 523 | 587 | 428 | **391** | 238 | 201 | 133 | **506** | 358 | 461 | 368 | **276** | 179 | 189 | 153 |
| 5M | B2 | **331** | 197 | <50 | <43 | <105 | <64 | <50 | <43 | **325** | 219 | <50 | <43 | <91 | <56 | <50 | <43 |
| 5M | B3 | **523** | 366 | 196 | 142 | **119** | 81 | <50 | <44 | **402** | 279 | 229 | 186 | **152** | 99 | <50 | <44 |
| 5M | B4 | **590** | 399 | 327 | 272 | **222** | 126 | 47 | <44 | **409** | 298 | 285 | 250 | **186** | 124 | 77 | 70 |
| 5M | B5 | **597** | 440 | 411 | 331 | **269** | 175 | 111 | 98 | **384** | 293 | 318 | 277 | **187** | 132 | 110 | 104 |
| 10M | B2 | **190** | 131 | <26 | <24 | <56 | <38 | <26 | <24 | **221** | 156 | <26 | <24 | <50 | <34 | <26 | <24 |
| 10M | B3 | **355** | 240 | 100 | 74 | **77** | 47 | <25 | <24 | **287** | 206 | 144 | 127 | **92** | 66 | <25 | <24 |
| 10M | B4 | **388** | 282 | 185 | 170 | **116** | 84 | 26 | <25 | **292** | 216 | 184 | 173 | **114** | 81 | 45 | 46 |
| 10M | B5 | **435** | 305 | 246 | 214 | **169** | 113 | 64 | 55 | **284** | 205 | 209 | 192 | **124** | 86 | 66 | 66 |

## Other datasets

QPS against recall at budget B4 (Exp-12):

![QPS against recall on five other datasets at budget B4](figures/fig_qps_recall.png)

A method without a curve stays below recall 0.85 at this budget. In the logged runs, the curve of OPQ-FS is too low on DEEP-256 and, by an estimate, on MSMARCO-1M ([PROTOCOL.md](PROTOCOL.md#7-what-to-know-when-reading-the-numbers)). On the 1M datasets ERA is faster than SAQ and on par with RaBitQ-Library: few vectors are scanned there, so the fixed cost of a query weighs more than the first pass. DEEP-96 has a single segment and serves as a control: there is nothing to allocate.

## E8Q

[E8Q](https://github.com/LuShuhang/E8Q) ([paper](https://arxiv.org/abs/2612.06162)) quantizes blocks of eight dimensions on the E8 lattice, at one bit per dimension or less. Its official code runs in the setting of all methods: codes, factors and ids in memory, no raw vectors. Its widest code is its one configuration at every budget; on MSMARCO it takes 144 bytes per vector, about half of B2. E8Q was timed together with ERA in processes of its own, on MSMARCO-10M and its prefixes with ERA at B2 (Exp-9 to Exp-12).

| dataset | k | E8Q: bytes | highest recall | ERA: budgets | highest recall | ERA / E8Q<br>at recall 0.8 | ERA / E8Q<br>at recall 0.85 | ERA / E8Q<br>at recall 0.9 |
|---|---|---|---|---|---|---|---|---|
| MSMARCO-10M, TREC queries | 10 | 144 | 0.781 | B2 | 0.922 | only ERA | only ERA | only ERA |
| MSMARCO-10M, TREC queries | 100 | 144 | 0.819 | B2 | 0.939 | 6.72x | only ERA | only ERA |
| MSMARCO-10M, held-out passages | 10 | 144 | 0.890 | B2 | 0.958 | 1.08x | 1.23x | only ERA |
| MSMARCO-10M, held-out passages | 100 | 144 | 0.871 | B2 | 0.959 | 1.10x | 1.93x | only ERA |
| MSMARCO-1.25M | 10 | 144 | 0.769 | B2 | 0.923 | only ERA | only ERA | only ERA |
| MSMARCO-1.25M | 100 | 144 | 0.811 | B2 | 0.937 | 3.22x | only ERA | only ERA |
| MSMARCO-2.5M | 10 | 144 | 0.787 | B2 | 0.923 | only ERA | only ERA | only ERA |
| MSMARCO-2.5M | 100 | 144 | 0.816 | B2 | 0.939 | 3.94x | only ERA | only ERA |
| MSMARCO-5M | 10 | 144 | 0.778 | B2 | 0.921 | only ERA | only ERA | only ERA |
| MSMARCO-5M | 100 | 144 | 0.815 | B2 | 0.938 | 5.73x | only ERA | only ERA |
| GIST | 10 | 136 | 0.698 | B2 to B5 | 0.944 to 0.988 | only ERA | only ERA | only ERA |
| GIST | 100 | 136 | 0.770 | B2 to B5 | 0.961 to 0.990 | only ERA | only ERA | only ERA |
| OpenAI-1536 | 10 | 208 | 0.863 | B2 to B5 | 0.942 to 0.986 | 0.98x to 1.12x | 1.60x to 1.84x | only ERA |
| OpenAI-1536 | 100 | 208 | 0.862 | B2 to B5 | 0.948 to 0.974 | 0.94x to 1.11x | 1.65x to 1.94x | only ERA |
| DEEP-256 | 10 | 48 | 0.634 | B4 to B5 | 0.955 to 0.976 | only ERA | only ERA | only ERA |
| DEEP-256 | 100 | 48 | 0.715 | B4 to B5 | 0.972 to 0.983 | only ERA | only ERA | only ERA |
| DEEP-96 | 10 | 32 | 0.492 | B2 to B5 | 0.699 to 0.969 | only ERA | only ERA | only ERA |
| DEEP-96 | 100 | 32 | 0.586 | B2 to B5 | 0.772 to 0.979 | only ERA | only ERA | only ERA |
| MSMARCO-1M | 10 | 144 | 0.918 | B2 to B5 | 0.971 to 0.995 | 0.90x to 0.97x | 0.90x to 0.98x | 0.98x to 1.06x |
| MSMARCO-1M | 100 | 144 | 0.873 | B2 to B5 | 0.960 to 0.991 | 0.86x to 0.97x | 1.01x to 1.14x | only ERA |

Over all budgets of the table and the recall levels 0.8 to 0.97, one thread: ERA alone reaches the recall in 128 cells, ERA is faster in 27, and E8Q is faster in 17, by at most 16%.

E8Q stores fewer bits than ERA, so its recall ends lower. It also reads every bit that it stores: on MSMARCO, these are 1,024 per scanned vector, against 228 to 276 in the first pass of ERA ([table above](#where-the-speedup-comes-from)). On MSMARCO-10M at k = 10 and nprobe = 384, a query therefore takes E8Q more than twice as long as ERA at B2. With few probed clusters the fixed cost of a query decides, and E8Q is on par or ahead, as in most comparisons on MSMARCO-1M. With one thread, it is also ahead in most comparisons below recall 0.8, which [`logs/e8q/summary.md`](../logs/e8q/summary.md) lists from 0.4 on.

## SAQ with every multiplier

SAQ bounds unread segments with a dataset statistic and a multiplier `m` (called alpha in the paper) that has to be tuned. The table gives its QPS for every value of its grid, in one process with ERA, whose coefficients are the same everywhere (Exp-13, Table 8). A multiplier that is too small does not reach the recall.

| dataset | B | SAQ m=2<br>recall 0.9 | SAQ m=3<br>recall 0.9 | SAQ m=4<br>recall 0.9 | SAQ m=6<br>recall 0.9 | SAQ m=8<br>recall 0.9 | SAQ m=12<br>recall 0.9 | ERA<br>recall 0.9 | SAQ m=2<br>recall 0.95 | SAQ m=3<br>recall 0.95 | SAQ m=4<br>recall 0.95 | SAQ m=6<br>recall 0.95 | SAQ m=8<br>recall 0.95 | SAQ m=12<br>recall 0.95 | ERA<br>recall 0.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GIST | B4 | 593 | 574 | 583 | 578 | 573 | 579 | **960** | 437 | 422 | 424 | 417 | 412 | 413 | **779** |
| OpenAI-1536 | B3 | <184 | <176 | 398 | 394 | 396 | 395 | **701** | <184 | <176 | 185 | 277 | 277 | 268 | **536** |
| DEEP-256 | B4 | 2814 | 2787 | 2798 | 2771 | 2786 | 2788 | **3620** | 1566 | 1607 | 1590 | 1563 | 1566 | 1564 | **1861** |
| MSMARCO-1M | B4 | <323 | 1063 | 1060 | 1080 | 1107 | 1114 | **1349** | <323 | <314 | 984 | 1026 | 1056 | 1061 | **1321** |
| MSMARCO-1.25M | B4 | <176 | 436 | 587 | 584 | 604 | 586 | **929** | <176 | <163 | 221 | 275 | 275 | 265 | **518** |
| MSMARCO-2.5M | B4 | <157 | <141 | 468 | 494 | 496 | 475 | **756** | <157 | <141 | <120 | 192 | 200 | 192 | **356** |
| MSMARCO-5M | B4 | <123 | <113 | 314 | 409 | 400 | 384 | **594** | <123 | <113 | <91 | 127 | 135 | 132 | **227** |
| MSMARCO-10M | B4 | <89 | <83 | <66 | 267 | 279 | 271 | **380** | <89 | <83 | <66 | 65 | 84 | 84 | **115** |
| MSMARCO-10M, held-out | B4 | <158 | <151 | <139 | 887 | 884 | 885 | **1120** | <158 | <151 | <139 | 481 | 683 | 727 | **944** |

ERA over SAQ with its fastest m: 1.16x to 1.94x (k = 10).

## Theory against measurement

Segmented codes concentrate their energy. Read at one bit per dimension, they have 1.5 to 5.5 times the variance of a code without segments that reads as many bits; the optimal allocation turns this loss into a gain (Exp-1, Exp-2, Table 4).

| dataset | B | segments (dimensions x bits) | density ratio | F | variance ratio, measured | predicted | bits, uniform | bits, optimal | saved |
|---|---|---|---|---|---|---|---|---|---|
| GIST | B2 | `64x8-192x4-256x2-448x0` | 28.2 | 3.29 | 3.29 | 3.36 | 512 | 203 | **2.52x** |
| GIST | B4 | `64x9-192x6-320x4-256x2-128x0` | 130.1 | 5.06 | 5.07 | 5.17 | 832 | 213 | **3.91x** |
| GIST | B5 | `64x9-192x7-320x5-320x3-64x0` | 148.3 | 5.43 | 5.49 | 5.55 | 896 | 216 | **4.15x** |
| OpenAI-1536 | B2 | `128x6-256x4-576x2-576x0` | 12.6 | 2.44 | 2.46 | 2.47 | 960 | 488 | **1.97x** |
| OpenAI-1536 | B3 | `128x7-256x5-448x3-448x2-256x0` | 30.9 | 3.04 | 3.06 | 3.08 | 1280 | 526 | **2.43x** |
| OpenAI-1536 | B4 | `192x8-448x5-384x3-512x2` | 40.8 | 3.21 | 3.19 | 3.23 | 1536 | 624 | **2.46x** |
| DEEP-256 | B4 | `64x6-192x3` | 11.6 | 2.58 | 2.57 | 2.61 | 256 | 159 | **1.61x** |
| DEEP-256 | B5 | `64x7-192x4` | 11.6 | 2.58 | 2.57 | 2.61 | 256 | 159 | **1.61x** |
| MSMARCO-1M | B2 | `128x5-448x3-448x0` | 3.7 | 1.49 | 1.49 | 1.50 | 576 | 484 | **1.19x** |
| MSMARCO-1M | B3 | `192x6-384x4-128x2-320x0` | 17.3 | 1.67 | 1.68 | 1.68 | 704 | 600 | **1.17x** |
| MSMARCO-1M | B4 | `192x8-384x5-256x2-192x0` | 25.6 | 1.94 | 1.95 | 1.95 | 832 | 604 | **1.38x** |
| MSMARCO-1M | B5 | `128x9-256x7-320x5-192x2-128x0` | 70.6 | 2.22 | 2.21 | 2.24 | 896 | 504 | **1.78x** |
| MSMARCO-10M | B2 | `128x5-448x3-448x0` | 3.7 | 1.50 | 1.50 | 1.51 | 576 | 482 | **1.20x** |
| MSMARCO-10M | B3 | `192x6-384x4-128x2-320x0` | 14.6 | 1.66 | 1.66 | 1.67 | 704 | 601 | **1.17x** |
| MSMARCO-10M | B4 | `192x8-384x5-256x2-192x0` | 21.1 | 1.92 | 1.92 | 1.93 | 832 | 607 | **1.37x** |
| MSMARCO-10M | B5 | `128x9-256x7-320x5-192x2-128x0` | 54.5 | 2.20 | 2.19 | 2.21 | 896 | 504 | **1.78x** |

![Variance of the first-pass estimate against the bits read](figures/fig_variance.png)

The variance and the calibration of the sketch codes follow the predictions without a fitted constant (Exp-3):

![Variance factor and calibration of the sketch codes](figures/fig_theory_constants.png)

A simulator that applies the error law and the pooled margin to the real vectors, with rotations of its own and without the engine, predicts how many blocks enter each stage and how many vectors are refined (Exp-4; [more](../theory/README.md#6-does-the-model-predict-the-engine)):

![Simulator against engine counters](figures/fig_simval.png)

## Limits

The gain grows with the scan volume, because stage 0 saves bytes per scanned vector (Exp-14): QPS with the tail sketch over the same configuration without it, at equal nprobe.

![Gain of the tail sketch against nprobe](figures/fig_sketch_gain.png)

Index construction is slower than for RaBitQ-Library (Exp-15). The times start from the given clusters and, for ERA, from the PCA matrix and the segment plan:

```text
MSMARCO-10M  ERA 123.6 to 168.4 s, RaBitQ-Library 27.4 to 41.0 s, ratio 3.71 to 4.74
  held-out   ERA 132.2 to 171.6 s, RaBitQ-Library 27.6 to 41.4 s, ratio 3.69 to 5.42
gist1m       ERA 9.4 to 12.2 s, RaBitQ-Library 2.3 to 3.6 s, ratio 3.42 to 4.01
openai1536   ERA 16.9 to 22.5 s, RaBitQ-Library 3.7 to 5.9 s, ratio 3.59 to 4.58
deep256      ERA 2.5 to 2.5 s, RaBitQ-Library 0.8 to 1.0 s, ratio 2.51 to 3.17
msmarco1m    ERA 8.5 to 12.6 s, RaBitQ-Library 2.5 to 3.9 s, ratio 2.67 to 3.47
deep10m      ERA 8.2 to 10.1 s, RaBitQ-Library 3.3 to 4.3 s, ratio 1.89 to 2.81
first 1250k  ERA 10.8 to 16.2 s, RaBitQ-Library 3.5 to 5.1 s, ratio 2.56 to 3.24
first 2500k  ERA 28.4 to 38.7 s, RaBitQ-Library 6.9 to 10.2 s, ratio 3.17 to 4.25
first 5m     ERA 59.5 to 78.4 s, RaBitQ-Library 13.7 to 20.5 s, ratio 3.41 to 4.33
all: ratio 1.89 to 5.42
```
