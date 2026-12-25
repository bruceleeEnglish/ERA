"""Rebuilds docs/RESULTS.md and docs/figures/*.png from the result files.
usage: [RESULTS=logs] python3 scripts/analysis/make_results.py [output folder=docs]        (needs numpy and matplotlib)"""
import contextlib, io, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tables  # noqa: E402
from curves import geomean  # noqa: E402
from text_numbers import B, K, RQ, exp15, ratios, values  # noqa: E402

DOCS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "docs")


def md(fn, *args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        fn(*args)
    return out.getvalue().strip()


def fig(name, text):
    return f"![{text}](figures/{name}.png)"


def headline():
    out = ["| MSMARCO-10M, TREC queries, equal memory budget and recall | SAQ | CAQ | RaBitQ-Library |", "|---|---|---|---|"]
    for part, name in (("", "1 query thread"), ("_mt16", "16 query threads")):
        c = []
        for f in ("saq_b%d", "caq_b%d", "lib_%dbit"):
            v = values([ratios(os.path.join(RQ, "final", f"msmarco10m_rq{part}_k{k}"), f"ours_b{b}", f % b) for k in K for b in B])
            c.append(f"**{geomean(v):.2f}x** ({min(v):.2f} to {max(v):.2f})")
        out.append(f"| {name}: QPS of ERA over | " + " | ".join(c) + " |")
    return "\n".join(out)


PAGE = """# Results

This page is generated from the files in [`logs/`](../logs) by `python3 scripts/analysis/make_results.py`; no measured number in its tables and figures is typed by hand.
`scripts/analysis/text_numbers.py` prints almost every further measured number that the text of the paper quotes, one block per experiment.

How to read it:

- **Budgets.** B2 to B5 are the bytes per vector of SAQ's index at 2 to 5 bits per dimension. A method is compared at a budget only if it needs at most as many bytes, and it runs with one configuration per budget, the widest that fits.
- **Equal recall.** A ratio compares the QPS at the same recall, interpolated on the QPS-recall curves. The levels are 0.8, 0.85, 0.9, 0.95 and 0.97, where both methods reach them.
- **Lib.** is the official [RaBitQ-Library](https://github.com/VectorDB-NTU/RaBitQ-Library) (Extended RaBitQ). SAQ and CAQ are the [official code of SAQ](https://github.com/howarlii/SAQ). Both are unmodified.
- The parameters of SAQ and ERA were selected with one rule on tuning queries, and all values of QPS and recall come from other queries. The protocol is in [PROTOCOL.md](PROTOCOL.md).

## MSMARCO-10M

10M passage embeddings of 1,024 dimensions and the queries of the TREC Deep Learning tracks (Exp-9).

{headline}

Geometric means over all budgets, k = 10 and 100, and recall levels; ranges in brackets.

{fig10}

Speedup per budget (Table 7):

{speedup}

## Where the speedup comes from

The base variant is the engine of ERA with the usual one-bit first pass. It reads the same segment codes and shares all code outside the first pass.
Counters and cycles on MSMARCO-10M at k = 10 and nprobe = 384 (Exp-8, Table 5):

{profile}

Ablation on MSMARCO-10M at recall 0.9 (Exp-7): every step adds one component, in one process.

{figladder10}

Ablation on the 1M datasets at recall 0.95 (Exp-6):

{figladder}

QPS relative to the base variant, all steps and recall levels:

{ablation}

## Growing data

QPS at equal recall on the first n vectors of the same corpus with the same queries, one thread (Exp-10, Table 6). `<x`: the method does not reach the recall within its nprobe sweep, and x is its QPS at the largest nprobe.

{scale}

## Other datasets

QPS against recall at budget B4 (Exp-12):

{fig1m}

A method without a curve stays below recall 0.85 at this budget. In the logged runs, the curve of OPQ-FS is too low on DEEP-256 and, by an estimate, on MSMARCO-1M ([PROTOCOL.md](PROTOCOL.md#7-what-to-know-when-reading-the-numbers)). On the 1M datasets ERA is faster than SAQ and on par with RaBitQ-Library: few vectors are scanned there, so the fixed cost of a query weighs more than the first pass. DEEP-96 has a single segment and serves as a control: there is nothing to allocate.

## E8Q

[E8Q](https://github.com/LuShuhang/E8Q) ([paper](https://arxiv.org/abs/2612.06162)) quantizes blocks of eight dimensions on the E8 lattice, at one bit per dimension or less. Its official code runs in the setting of all methods: codes, factors and ids in memory, no raw vectors. Its widest code is its one configuration at every budget; on MSMARCO it takes 144 bytes per vector, about half of B2. E8Q was timed together with ERA in processes of its own, on MSMARCO-10M and its prefixes with ERA at B2 (Exp-9 to Exp-12).

{e8q}

E8Q stores fewer bits than ERA, so its recall ends lower. It also reads every bit that it stores: on MSMARCO, these are 1,024 per scanned vector, against 228 to 276 in the first pass of ERA ([table above](#where-the-speedup-comes-from)). On MSMARCO-10M at k = 10 and nprobe = 384, a query therefore takes E8Q more than twice as long as ERA at B2. With few probed clusters the fixed cost of a query decides, and E8Q is on par or ahead, as in most comparisons on MSMARCO-1M. With one thread, it is also ahead in most comparisons below recall 0.8, which [`logs/e8q/summary.md`](../logs/e8q/summary.md) lists from 0.4 on.

## SAQ with every multiplier

SAQ bounds unread segments with a dataset statistic and a multiplier `m` (called alpha in the paper) that has to be tuned. The table gives its QPS for every value of its grid, in one process with ERA, whose coefficients are the same everywhere (Exp-13, Table 8). A multiplier that is too small does not reach the recall.

{saqm}

## Theory against measurement

Segmented codes concentrate their energy. Read at one bit per dimension, they have 1.5 to 5.5 times the variance of a code without segments that reads as many bits; the optimal allocation turns this loss into a gain (Exp-1, Exp-2, Table 4).

{energy}

{figvariance}

The variance and the calibration of the sketch codes follow the predictions without a fitted constant (Exp-3):

{figconstants}

A simulator that applies the error law and the pooled margin to the real vectors, with rotations of its own and without the engine, predicts how many blocks enter each stage and how many vectors are refined (Exp-4; [more](../theory/README.md#6-does-the-model-predict-the-engine)):

{figsimval}

## Limits

The gain grows with the scan volume, because stage 0 saves bytes per scanned vector (Exp-14): QPS with the tail sketch over the same configuration without it, at equal nprobe.

{figgain}

Index construction is slower than for RaBitQ-Library (Exp-15). The times start from the given clusters and, for ERA, from the PCA matrix and the segment plan:

```text
{build}
```
"""


def main():
    os.makedirs(os.path.join(DOCS, "figures"), exist_ok=True)
    subprocess.run([sys.executable, os.path.join(HERE, "figures.py"), os.path.join(DOCS, "figures")], check=True, stdout=subprocess.DEVNULL)
    page = PAGE.format(
        headline=headline(), speedup=md(tables.speedup), profile=md(tables.profile), ablation=md(tables.ablation), scale=md(tables.scale), saqm=md(tables.saqm), e8q=md(tables.e8q),
        energy=md(tables.energy), build="\n".join(line[2:] for line in md(exp15).split("\n")[1:]),
        fig10=fig("fig_qps_recall_10m_rq", "QPS against recall on MSMARCO-10M with TREC queries, one query thread, budgets B2 to B5"),
        figladder10=fig("fig_ladder10m", "Ablation on MSMARCO-10M"), figladder=fig("fig_ladder", "Ablation on the 1M datasets"),
        fig1m=fig("fig_qps_recall", "QPS against recall on five other datasets at budget B4"),
        figvariance=fig("fig_variance", "Variance of the first-pass estimate against the bits read"),
        figconstants=fig("fig_theory_constants", "Variance factor and calibration of the sketch codes"),
        figsimval=fig("fig_simval", "Simulator against engine counters"), figgain=fig("fig_sketch_gain", "Gain of the tail sketch against nprobe"))
    with open(os.path.join(DOCS, "RESULTS.md"), "w", encoding="utf-8") as f:
        f.write(page)
    print(f"wrote {os.path.normpath(DOCS)}/RESULTS.md and its figures")


if __name__ == "__main__":
    main()
