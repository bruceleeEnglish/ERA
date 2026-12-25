"""Table of the measured first-pass variance (scripts/model/measure_variance.py -> <results>/variance/<tag>.json), per segment
plan, mean over the two draws of the rotations:
  density ratio    max / min over the coded segments of delta_s = rms(w_s) / d_s
  F                D_C sum_s E[w_s^2] / d_s / (sum_s rms w_s)^2, the loss factor of the uniform allocation
  (W/w_g)^2        (sum_s rms w_s)^2 / E[w_g^2]
  ratio            variance of the uniform one-bit first pass over that of one rotation of all coded dimensions at one bit:
                   measured, and predicted (D_C - 1) sum_s E[w_s^2] / (d_s - 1) / E[w_g^2]
  measured / law   measured variance over the variance that the error law gives for the stored code words: the range over
                   all measured points of the plan (every design and budget)
  bits             the first optimal allocation whose measured variance is at or below that of the uniform one-bit first
                   pass: its bits per draw, D_C, and the saving D_C / bits (measured; in brackets from the model)
  stage 0          the selected first stage of ERA: its bits, and its measured variance relative to the uniform first pass
usage: [RESULTS=logs] python3 scripts/analysis/variance_table.py [folder]"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT as RESULTS  # noqa: E402

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(RESULTS, "variance")
NAMES = [("gist", "GIST"), ("openai", "OpenAI-1536"), ("deep256", "DEEP-256"), ("msmarco1m_b23", "MSMARCO-1M"), ("msmarco1m", "MSMARCO-1M"),
         ("msmarco10m", "MSMARCO-10M")]     # msmarco1m_b23: the B2 and B3 plans of MSMARCO-1M, measured in a second run
# stage 0 of ERA per plan (lead planes and sketch, the configurations selected on the tuning queries); a configuration
# without a sketch is not a measured point of the "era" design
STAGE0 = {("gist", "64x8-192x4-256x2-448x0"): "L2 simplex 64", ("gist", "64x9-192x6-320x4-256x2-128x0"): "L3 simplex 96",
          ("openai", "128x6-256x4-576x2-576x0"): "L1 simplex 128", ("openai", "128x7-256x5-448x3-448x2-256x0"): "L1 simplex 96",
          ("msmarco1m", "192x8-384x5-256x2-192x0"): "L1 simplex 128",
          ("msmarco10m", "128x5-448x3-448x0"): "L1 simplex 64", ("msmarco10m", "192x6-384x4-128x2-320x0"): "L1 simplex 64",
          ("msmarco10m", "192x8-384x5-256x2-192x0"): "L1 simplex 64", ("msmarco10m", "128x9-256x7-320x5-192x2-128x0"): "L1 simplex 96"}


def mean(xs):
    xs = list(xs)
    return sum(xs) / len(xs)


def main():
    print("| dataset | plan | pairs | density ratio | F | (W/w_g)^2 | ratio measured | ratio predicted | measured / law | "
          "bits at equal variance | of D_C | saving (model) | stage 0: bits, relative variance |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for tag, name in NAMES:
        p = os.path.join(ROOT, f"{tag}.json")
        if not os.path.exists(p):
            continue
        j = json.load(open(p))
        plans = []
        for r in j["runs"]:
            if r["plan"] not in plans:
                plans.append(r["plan"])
        for plan in plans:
            runs = [r for r in j["runs"] if r["plan"] == plan]
            r0 = runs[0]
            d = [x[0] for x in r0["coded"]]
            rms = [math.sqrt(x) for x in r0["ms_w"]]
            dens = [w / dd for w, dd in zip(rms, d)]
            F = r0["DC"] * sum(w2 / dd for w2, dd in zip(r0["ms_w"], d)) / sum(rms) ** 2
            wg = sum(rms) ** 2 / r0["ms_wg"]
            pred = (r0["DC"] - 1) * sum(w2 / (dd - 1) for w2, dd in zip(r0["ms_w"], d)) / r0["ms_wg"]
            meas, lem, eq, eqm, st0 = [], [], [], [], []
            for r in runs:
                pt = {(x["design"], x["label"]): x for x in r["points"]}
                u1, g1 = pt[("uniform", "sign 1")], pt[("global", "sign 1")]
                meas.append(u1["mse"] / g1["mse"])
                lem += [x["mse"] / x["lemma"] for x in r["points"]]
                opt = sorted((x for x in r["points"] if x["design"] == "optimal"), key=lambda x: x["bits"])
                eq.append(next(x["bits"] for x in opt if x["mse"] <= u1["mse"]))
                eqm.append(next(x["bits"] for x in opt if x["model"] <= u1["model"]))
                s = STAGE0.get((tag, plan))
                if s and ("era", s) in pt:
                    st0.append((pt[("era", s)]["bits"], pt[("era", s)]["mse"] / u1["mse"]))
            st = f"{STAGE0[(tag, plan)]}: {st0[0][0]} bits, {mean(x[1] for x in st0):.2f}" if st0 else "-"
            print(f"| {name} | {plan} | {j['pairs']} | {max(dens) / min(dens):.1f} | {F:.2f} | {wg:.3f} | "
                  f"{' / '.join(f'{x:.3f}' for x in meas)} | {pred:.3f} | {min(lem):.3f}-{max(lem):.3f} | "
                  f"{' / '.join(str(x) for x in eq)} | {r0['DC']} | {r0['DC'] / mean(eq):.2f} ({r0['DC'] / mean(eqm):.2f}) | {st} |")


if __name__ == "__main__":
    main()
