#!/usr/bin/env python3
"""Check rational certificates for four small rare-good classification fixtures.

This checks each finite permutation, supplied LP certificates, and the closure
reduction. It is not a generic optimizer or an equilibrium/entropy proof: every
certificate is supplied, no signal is built and no entropy is computed. The
printed "Classification" lines state what the theorem implies for the fixture.

Usage: python3 -I check_classification.py
"""
from fractions import Fraction as F
from itertools import combinations, permutations


def require(ok, message):
    if not ok:
        raise ValueError(message)


def subsets(v):
    v = tuple(sorted(v))
    return tuple(frozenset(s) for k in range(len(v)+1) for s in combinations(v,k))


def ordered(v, gains):
    data = {}
    for order in permutations(v):
        a = frozenset()
        row = {}
        for i in order:
            row[i] = gains(i, a)
            a |= {i}
        data[order] = row
    return data


def check_monotonic(v, g):
    states = [subsets(set(v)-{i}) for i in v]
    for i, sets in zip(v, states):
        require(all(g(i,a) <= g(i,b) for a in sets for b in sets if a <= b),
                "nonmonotone payoff gains")


def averages(v, data, lottery, strict=False):
    require(sum(lottery.values()) == 1 and min(lottery.values()) > 0, "invalid lottery")
    mu = tuple(sum((mass*data[o][i] for o,mass in lottery.items()), F(0)) for i in v)
    require(all(x > 0 if strict else x >= 0 for x in mu), "invalid primal certificate")
    return ", ".join(map(str, mu))


def dual(v, data, weights, expected_max):
    require(set(v) == set(weights) and min(weights.values()) >= 0
            and max(weights.values()) > 0, "invalid dual weights")
    scores = [sum(weights[i]*row[i] for i in v) for row in data.values()]
    require(max(scores) == expected_max, "incorrect dual maximum")
    if expected_max == 0:
        for order,row in data.items():
            score = 0
            for i in order:
                score += weights[i]*row[i]
                require(score <= 0, "positive weighted prefix")
    return scores


def closure(outside, tight, g):
    """Explore all enumerated paths so this program checks choice independence."""
    def visit(s):
        choices = [i for i in tight-s if g(i,outside|s) == 0]
        require(all(g(i,outside|s) <= 0 for i in tight-s), "positive gain along legal prefix")
        if not choices:
            return {s}
        return set().union(*(visit(s|{i}) for i in choices))
    leaves = visit(frozenset())
    require(len(leaves) == 1, "closure depends on order")
    return leaves.pop()


def delete(v, g, data, weights):
    tight = frozenset(i for i in v if weights[i] > 0)
    h = tuple(i for i in v if i not in tight)
    closed = {a:closure(a,tight,g) for a in subsets(h)}
    require(all(closed[a] <= closed[b] for a in closed for b in closed if a <= b),
            "closure is not monotone")
    if closed[frozenset(h)] != tight:
        for order,row in data.items():
            acc = 0
            seen = []
            for i in order:
                acc += weights[i]*row[i]
                seen.append(acc)
            require(min(seen) < 0, "no strict dark prefix")
        return h, closed, None
    def reduced(i,a):
        return g(i,a|closed[a])
    check_monotonic(h,reduced)
    reduced_data = ordered(h,reduced)
    for order,row in data.items():
        if all(row[i] == 0 for i in tight):
            proj = tuple(i for i in order if i not in tight)
            require(all(reduced_data[proj][i] >= row[i] for i in h),
                    "reduced gains do not dominate eligible full order")
    return h, closed, reduced


def cycle():
    v = (0,1,2)
    def g(i,a):
        if len(a) == 2:
            return F(1)
        if (i-1)%3 in a:
            return F(0)
        if (i+1)%3 in a:
            return F(-1,2)
        return F(-1)
    check_monotonic(v,g)
    data = ordered(v,g)
    lot = {(i,(i+1)%3,(i+2)%3):F(1,3) for i in v}
    mu = averages(v,data,lot)
    w = {i:F(1) for i in v}
    dual(v,data,w,F(0))
    _, closed, reduced = delete(v,g,data,w)
    require(reduced is None and closed[frozenset()] == frozenset(), "cycle should fail closure")
    # At empty context, pairwise cross-marginal ratios around the directed
    # cycle are 1/2. A positive weighted potential would require product=1.
    ratio = F(1)
    for i in v:
        j = (i+1)%3
        ratio *= (g(i,frozenset({j}))-g(i,frozenset())) / (g(j,frozenset({i}))-g(j,frozenset()))
    require(ratio == F(1,8), "expected a nonpotential fixture")
    print(f"Nonpotential three-cycle: weak mean ({mu}), dual max 0, closure empty.")
    print(f"  All {len(data)} orders have a negative prefix; cross-ratio product {ratio}.")
    print("  Classification: logarithmic cost.")


def gate(k):
    v = ("A","C","D")
    def g(i,a):
        if i == "A":
            return F(-1) + ("C" in a)
        if i == "C":
            return F(-1) + 2*("D" in a)
        return F(-1) + 2*("C" in a) + k*("A" in a)
    check_monotonic(v,g)
    data = ordered(v,g)
    s = F(9,20) if k else F(1,2)
    lot = {("C","A","D"):s,("D","C","A"):1-s}
    mu = averages(v,data,lot)
    dual(v,data,{"A":F(1),"C":F(0),"D":F(0)},F(0))
    h, closed, red = delete(v,g,data,{"A":F(1),"C":F(0),"D":F(0)})
    require(red is not None and h == ("C","D"), "gate must reduce")
    require(all(closed[a] == (frozenset({"A"}) if "C" in a else frozenset())
                for a in closed), "incorrect gate closure")
    short = ordered(h,red)
    mean_red = averages(h,short,{("C","D"):s,("D","C"):1-s},strict=bool(k))
    print(f"Gate with bonus {k}: weak mean ({mu}), dual max 0; closure adds A iff C preceded.")
    print(f"  Reduced C,D mean ({mean_red}); all {len(data)} full and {len(short)} reduced orders checked.")
    if k:
        print("  Classification: bounded cost after deletion.")
    else:
        w = {i:F(1) for i in h}
        dual(h,short,w,F(0))
        _,_, rr = delete(h,red,short,w)
        require(rr is None, "critical reduced pair should fail closure")
        print("  Classification: logarithmic cost after deletion.")


def infeasible():
    v = (0,1)
    def g(i,a):
        return F(1,2) if a else F(-1)
    check_monotonic(v,g)
    data = ordered(v,g)
    dual(v,data,{i:F(1) for i in v},F(-1,2))
    print(f"Risk-dominated two-player fixture: {len(data)} orders; dual max -1/2.")
    print("  Classification: infeasible when the good-state prior is sufficiently small.")


def main():
    cycle()
    gate(F(1,2))
    gate(F(0))
    infeasible()
    print("All exact finite classification certificates passed.")


if __name__ == "__main__":
    main()
