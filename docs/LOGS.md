# The logs

[`logs/`](../logs) holds the raw output of every run behind the paper: about 2,200 small files, 13 MB. `bash scripts/analysis/all.sh` turns them into Tables 4 to 8, Figures 3 to 9 and almost every measured number of the text in ten seconds.

## Folders

| folder | content | experiments |
|---|---|---|
| `10m/rq/` | MSMARCO-10M with the 1,677 TREC queries | 5, 7, 8, 9, 10, 14, 15 |
| `10m/ho/` | MSMARCO-10M with 1,000 held-out passages as queries | 5, 11, 15 |
| `1m/<dataset>/` | GIST, OpenAI-1536, DEEP-256, MSMARCO-1M, DEEP-96 (`deep10m`) | 5, 12, 14, 15 |
| `1m/ladder/` | ablation on the 1M datasets | 6 |
| `1m/simval/` | counters of the engine (`prof/`), output of the simulator (`sim/`), their comparison (`validate.txt`) | 4 |
| `scale/{1250k,2500k,5m}/` | prefixes of MSMARCO-10M | 10, 15 |
| `saqm/<dataset>/` | SAQ with every multiplier, in one process with ERA | 13 |
| `e8q/<dataset>/` | E8Q and ERA, in processes of their own | 9, 10, 11, 12 |
| `variance/`, `codes/` | the first pass and the sketch codes without the engine | 1, 2, 3 |

Inside the folder of a dataset:

| file or folder | content |
|---|---|
| `design_rule.txt`, `candidates.txt` | scales measured on tuning queries, the interval of sketch sizes, the candidates of ERA per budget (for the 1M datasets: the rule in `1m/design_rule/`, the candidates in `selection.txt`) |
| `tuneA/`, `tuneB/`, `tuneAedge/` | tuning runs of SAQ, of ERA, and of SAQ with the extended grid |
| `selection.txt` | the decision; the last line holds the chosen values, `SAQM` for SAQ and `OURSC` for ERA. `l1s64z2.5` means L = 1, M = 64, z_T = 2.5 |
| `final/` | the report runs. `_k10` and `_k100` are the two values of k, `_mt16` is the run with 16 query threads |
| `final_edge/`, `selection_edge.txt` | `10m/ho` only: B2, B3 and B5 run again after the extension of SAQ's grid; the analysis uses these for the three budgets and `final/` for B4 |
| `ladder/`, `prof/` | `10m/rq` only: ablation, scan statistics |
| `tune/`, `test_e8q.log`, `final_repeat/` | `e8q` only: E8Q with the three lengths of its lookup tables on the tuning queries (`selection.txt`: the choice); the arm compared with E8Q's own index; a process that was run again ([PROTOCOL.md](PROTOCOL.md#8-history-of-the-protocol)), which replaces the one in `final/` |

In a folder with results: `arms*.txt` is the exact list of arms given to the program (none in `prof/`), `*.log` its output (build times, layouts, placement trials, memory), and one CSV file per arm holds the measurements. Most processes measured both values of k; their log is then only in the `_k10` folder. `chain.log` has the start time of every tuning and report run.

## Columns of a result file

| column | meaning |
|---|---|
| `dataset`, `method`, `code`, `mode` | labels. `method` may contain commas; `scripts/analysis/curves.py` reads it correctly |
| `bits_per_dim`, `bytes_per_vector` | for SAQ and CAQ the size of the index file divided by the number of vectors, including padding; the analysis uses the layout formula of [`layout.py`](../scripts/model/layout.py) for these two |
| `build_s`, `build_threads` | build time without clustering and PCA; `NA` for SAQ and CAQ |
| `nprobe`, `k`, `recall` | recall@k over the queries of the run |
| `qps`, `latency_ms` | from the median of the timed rounds |
| `time_min_s`, `time_max_s`, `repeats` | fastest and slowest round, number of rounds |
| `scanned_per_query`, `exact_per_query` | vectors in the probed clusters; vectors whose full code was read. `NA` for all methods but ERA and the base variant |
| `protocol`, `memory_numa` | `interleaved` or `interleaved-mt16-batch32`; memory of the process per NUMA node after the build |
| `kappa`, `lut` | not used here |

## Names that differ from the paper

The logs are the original files and keep the names used during development. Only paths, user names and host names were removed.

| in the logs | in the paper |
|---|---|
| `Ours: segmented v2`, arms `seg2x:…`, tags `ours_b*` | ERA |
| `seg2x:…:saq`, tags `base_b*`, `lad_b*_a0_saq` | base variant. The word `saq` here names the *scan rule* (one bit per dimension of every segment, margins added), not SAQ's code |
| `lad_b*_a1_pool`, `a2_lead`, `a3_sketch`, `a4_code`, `a5_fp16` | the steps of the ablation; `a5_fp16` is ERA |
| `ablsk_b*` | ERA without its sketch |
| `oursn_b*`, `saqn_b*` | query PCA outside the timed region |
| `lib_*bit` | Extended RaBitQ in RaBitQ-Library |
| `e8q_b1` | E8Q at one bit per dimension; `e8q_b1_e16`, `_e32`, `_e64`: length of its tables |
| `uni` | base variant in `prof_lines.txt` |
| `[seg2 stats]`, `[seg2 prof]` | counters and cycles; the released code prints `[era stats]`, `[era prof]` |
| `m2` … `m24` | the multiplier of SAQ, alpha in the paper |
| `results_<x>/…` in `chain.log` and other logs | `<x>/…`; `results_e8q_repeat/<dataset>/final/…` is `e8q/<dataset>/final_repeat/…` |
| designs in `1m/simval/sim/*.json`: `TGs96 lead L3, then tail 1 bit zT=2.5` (GIST), `TGs128 lead 1, …` (MSMARCO), `pool1: lead 1 bit` (DEEP-256) | the first stage of ERA. `saq1: …` is the base variant; the other designs are variants that the simulator also evaluated |

Two details:

- The interval of the sketch size in `design_rule.txt` is computed from the *mean* scales, as it was during the experiments. The paper states it with root mean squares. The two differ by less than 1% on most plans and by up to 6% on GIST; the script prints both.
- The flags `g` and `q` in `seg2x:gcsrq8h:…` switch on optimizations that are always on in the released code, which accepts and ignores them.
