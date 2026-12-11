#!/usr/bin/env python3
"""Exact check of the three-actor fractional total-correlation coefficient.

Rational checks only: the LP certificate for beta=5/3, and a finite signal
whose rank incentives and marginal histograms are checked exactly. The
total-correlation formula printed at the end is derived by hand from the
checked histograms (see the comments in check_signal); it is not computed
here. check_independent.py tcformula evaluates it from the signal law.
No numerical logarithms, optimizer, or external libraries are used.

Usage: python3 -I check_tc_coefficient.py
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations

ACTORS = (1, 2, 3)
ORDERS = tuple(permutations(ACTORS))
A, B = F(2), F(1)
ORDER_A, ORDER_B = (1, 2, 3), (2, 3, 1)


def gain(i, prefix):
    if i == 1:
        return B if {2, 3} <= set(prefix) else -A
    if i == 2:
        return A if 1 in prefix else -B
    return F(0) if 2 in prefix else F(-1)


def order_gains(order):
    return tuple(gain(i, order[:order.index(i)]) for i in ACTORS)


def check_cut(weights, cut):
    assert sum(weights.values()) == 1
    for order in ORDERS:
        assert weights[order] >= cut[order][0] >= cut[order][1] >= cut[order][2] >= 0
    for i in ACTORS:
        early = sum(order_gains(o)[i-1] * cut[o][o.index(i)] for o in ORDERS)
        late = sum(order_gains(o)[i-1] * (weights[o] - cut[o][o.index(i)])
                   for o in ORDERS)
        assert early >= 0 and late >= 0


def check_lp():
    expected = {
        (1, 2, 3): (-2, 2, 0), (1, 3, 2): (-2, 2, -1),
        (2, 1, 3): (-2, -1, 0), (2, 3, 1): (1, -1, 0),
        (3, 1, 2): (-2, 2, -1), (3, 2, 1): (1, -1, -1),
    }
    observed = {o: order_gains(o) for o in ORDERS}
    assert observed == expected

    # Dual lambda=(1,1,1) excludes all strict-negative score orders.
    assert all(sum(v) <= 0 for v in observed.values())
    assert {o for o, v in observed.items() if sum(v) == 0} == {ORDER_A, ORDER_B}
    # Remaining two actors require -a*w+b*(1-w) >= 0 and its negative >= 0.
    w = B / (A + B)
    weights = {o: {ORDER_A: w, ORDER_B: 1-w}.get(o, F(0)) for o in ORDERS}
    assert tuple(sum(weights[o]*observed[o][i] for o in ORDERS)
                 for i in range(3)) == (0, 0, 0)

    # Since each actor has total mean 0, each early signed sum must equal 0.
    # At any feasible cut, write x=(x1,x2,x3) for 123 and y=(y1,y2,y3) for 231.
    # The rows are -a*x1+b*y3=0 and a*x2-b*y1=0. Their linear combination
    # is -a*(x1-x2)-b*(y1-y2)-b*(y2-y3)=0, all three terms nonpositive.
    # The last 123 gap does not occur in this equality.
    cut_row1 = (-A, 0, 0, 0, 0, B)
    cut_row2 = (0, A, 0, -B, 0, 0)
    gap_rows = ((1,-1,0,0,0,0), (0,0,0,1,-1,0), (0,0,0,0,1,-1))
    assert tuple(s+t for s,t in zip(cut_row1,cut_row2)) == tuple(
        -sum(c*g[j] for c,g in zip((A,B,B),gap_rows)) for j in range(6))
    cut = {o: (F(0),)*3 for o in ORDERS}
    cut[ORDER_A] = (F(1,6), F(1,6), F(1,12))
    cut[ORDER_B] = (F(1,3),)*3
    check_cut(weights, cut)
    assert cut[ORDER_A][1] - cut[ORDER_A][2] == F(1,12)
    beta = w + 2*(1-w)
    assert beta == F(5,3)
    for order in ORDERS:
        print("order", ''.join(map(str,order)), "gains", *expected[order])
    print("unique weak lottery: 123=1/3, 231=2/3")
    print("forced supported gaps: 123 first; 231 first and second")
    print("open 123 midpoint gap: 1/12; beta=5/3")


def check_signal(m):
    assert m >= 3
    # Ranks for 123 split into a shared pair and an independent later rank.
    # Ranks for 231 use a common base s and consecutive integer offsets.
    bad = {(s,s+1,t): F(1,3*m*m) for s in range(1,m+1)
           for t in range(m+3,2*m+3)}
    bad.update({(s+2,s,s+1):F(2,3*m) for s in range(1,m+1)})
    assert sum(bad.values()) == 1 and len(bad) == m*m+m
    marg = [Counter() for _ in ACTORS]
    net = [Counter() for _ in ACTORS]
    for ranks, prob in bad.items():
        assert len(set(ranks)) == 3
        order = tuple(sorted(ACTORS, key=lambda i: ranks[i-1]))
        assert order in (ORDER_A, ORDER_B)
        for i, g in zip(ACTORS, order_gains(order)):
            marg[i-1][ranks[i-1]] += prob
            net[i-1][ranks[i-1]] += prob*g

    # At these exact odds there is enough G mass to cover every negative
    # signed B type mass, plus a strictly positive payment to every type.
    odds = F(2,m)
    debit_totals = []
    for i in range(3):
        debits = {t: max(-net[i][t],0) for t in marg[i]}
        spent = sum(debits.values()) / odds
        debit_totals.append(sum(debits.values()))
        assert spent < 1
        spare = (1-spent) / len(debits)
        good_marginal = {t: d/odds + spare for t,d in debits.items()}
        assert sum(good_marginal.values()) == 1
        # Independent G draws from these marginals; G gains are uniformly 1.
        assert all(net[i][t]+odds*good_marginal[t] > 0 for t in marg[i])
    assert debit_totals == [F(4,3*m),F(2,3*m),F(0)]

    low, mid, high = F(1,3*m), F(1,m), F(2,3*m)
    assert Counter(marg[0].values()) == {low:2, mid:m-2, high:2}
    assert Counter(marg[1].values()) == {low:1, mid:m-1, high:1}
    assert Counter(marg[2].values()) == {low:m, high:m}
    assert Counter(bad.values()) == {F(1,3*m*m):m*m, high:m}
    # Identical branch entropy cancels between actor 3 and the full joint law.
    # H1+H2 = 2*log2(m) + [log2(3)+2*log2(3/2)]/m, and
    # H3-Hjoint = -(1/3)*log2(m), giving the exact expression below.
    print(f"M={m}: exact atoms={len(bad)}; odds={odds}; B debits="
          + ','.join(map(str,debit_totals)) + "; all rank incentives strict")


def main():
    check_lp()
    for m in (4, 17, 64):
        check_signal(m)
    print("TC (derived by hand from the checked histograms)="
          "5/3*log2(M)+(log2(3)+2*log2(3/2))/M")


if __name__ == "__main__":
    main()
