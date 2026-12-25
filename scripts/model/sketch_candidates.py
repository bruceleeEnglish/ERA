"""The configurations of ERA that are tuned for each memory budget, from the design rule and the layout, before any search.

For every number L = 1, 2, 3 of lead planes whose layout fits the budget (layout.py): the lead alone, and the lead with
sketches of M* - 64, M* and M* + 64 bits, where M* is the size of design_rule.py for that L, rounded to a multiple of 32 (the
value for sign bits if the simplex code of that size needs more than the dimensions of the tail).  A size over the budget or
without room for its simplex code is replaced by the largest multiple of 32 that fits, a size below 32 is dropped.

Output, one line per budget: B, the candidates l<L>[s<M>z2.5] (2.5: the coefficient z_T of the sketch, a constant), the budget.
usage: python3 scripts/model/sketch_candidates.py --rule <output of design_rule.py> --plans "B:plan ..." --budgets "B:bytes ..." """
import argparse
import re

from layout import era_bytes, parse_plan


def read_rule(path):
    """{plan: {L: (size for the simplex code, size for sign bits)}} from the mean scales, as in the experiments"""
    out, plan = {}, None
    for line in open(path):
        m = re.match(r"plan (\S+):", line)
        if m:
            plan = m.group(1)
        m = re.match(r"\s+rule M \(simplex code\): (.*?)\s+\(sign code: (.*?)\)", line)
        if m:
            simplex, sign = (dict(re.findall(r"L(\d): (\d+)", x)) for x in m.groups())
            out[plan] = {int(L): (int(v), int(sign[L])) for L, v in simplex.items()}
    return out


def candidates(plan, budget, rule):
    """-> [(L, M)], M = 0 without a sketch"""
    segs, out = parse_plan(plan), []
    coded = [d for d, b, _ in segs if b > 0]
    tail = sum(coded) - coded[0]
    for L in range(1, min(segs[0][1], 3) + 1):
        if era_bytes(plan, L) > budget:
            continue
        out.append((L, 0))
        largest = max((M for M in range(32, tail // 4 + 1, 32) if era_bytes(plan, L, M) <= budget), default=0)
        simplex, sign = rule[L]
        star = 32 * round(simplex / 32)
        if 4 * star > tail:
            star = 32 * round(sign / 32)
        for M in (star - 64, star, star + 64):
            M = min(M, largest)
            if M >= 32 and (L, M) not in out:
                out.append((L, M))
    return out


def name(L, M):
    return f"l{L}" + (f"s{M}z2.5" if M else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rule", required=True)
    ap.add_argument("--plans", required=True)
    ap.add_argument("--budgets", required=True)
    a = ap.parse_args()
    rule, budget = read_rule(a.rule), dict(e.split(":") for e in a.budgets.split())
    for e in a.plans.split():
        b, plan = e.split(":")
        c = candidates(plan, float(budget[b]), rule[plan])
        print(f"{b} {','.join(name(L, M) for L, M in c)} {budget[b]}   # {plan}: "
              + ", ".join(f"{name(L, M)} {era_bytes(plan, L, M):g} B" for L, M in c)
              + "; rule " + ", ".join(f"L{L} {x}/{y}" for L, (x, y) in rule[plan].items()) + " bits (simplex/sign)")


if __name__ == "__main__":
    main()
