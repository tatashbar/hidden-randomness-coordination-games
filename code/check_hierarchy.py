#!/usr/bin/env python3
"""Check the rational certificates of the depth chain (sharp examples).

Usage: python3 -I check_hierarchy.py [n ...]
Defaults to n=3, 4, 5. Exponential enumeration is intentional for the small
fixtures. The checks use closed-form dual and primal witnesses, not an LP
solver; the filtering of admissible orders between stages rests on the
arguments stated in the comments. This is not the polynomial algorithm of
the paper. The analytic entropy expansion is outside the scope of this program.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from sys import argv


def gain(n, i, before):
    if i == 1:
        return 1 if len(before) == n-1 else -1
    if i == n:
        return 2 if before else -2
    return 2 if i-1 in before else -2


def vector(order):
    n = len(order)
    where = {i: j for j, i in enumerate(order)}
    return tuple(gain(n, i, order[:where[i]]) for i in range(1,n+1))


def structure(order, k):
    """Closed-form allowable order on the k-th-core face, before optimizing k."""
    if order[-1] == 1:
        return order[-(k-1):] == tuple(range(k-1,0,-1))
    a = order.index(1)
    return (order[a:a+k-1] == tuple(range(1,k))
            and order.index(k) >= a+k-1)


def marked(order, k):
    if k == 1:
        return set()
    positions = [order.index(i)+1 for i in range(1,k+1)]
    return set(range(min(positions),max(positions)))


def payoff_masses(law, values, n):
    pre = [Q(0)]*n
    post = [Q(0)]*n
    assert sum(law.values()) == 1
    for (o,j), mass in law.items():
        assert mass > 0 and 0 <= j <= n
        prefs = set(o[:j])
        for i, g in enumerate(values[o],start=1):
            (pre if i in prefs else post)[i-1] += mass*g
    return pre, post


def witness(o,j,k,forward,reverse,values,n):
    """Realize any cut that does not split the k-th core."""
    signmate = forward if o[-1] == 1 else reverse
    endpoint = n if 1 in o[:j] else 0
    law = Counter({(donor,m):Q(1,5) for donor in (forward,reverse)
                                  for m in (0,n)})
    law[(o,j)] += Q(1,10)
    law[(signmate,endpoint)] += Q(1,10)
    pre,post = payoff_masses(law,values,n)
    assert pre[:k] == post[:k] == [0]*k
    assert all(v > 0 for v in pre[k:]+post[k:])
    assert law[(o,j)] > 0
    return law


def check_chain(n):
    assert n >= 2
    actors = tuple(range(1,n+1))
    for i in actors:
        opponents = tuple(j for j in actors if j != i)
        for m in range(n):
            for a in combinations(opponents,m):
                assert all(gain(n,i,a) <= gain(n,i,a+(j,))
                           for j in opponents if j not in a)
    orders = tuple(permutations(actors))
    values = {o: vector(o) for o in orders}
    # This nonpositive dual excludes all orders outside the two sign classes.
    for o,v in values.items():
        score = 2*v[0]+v[1]
        eligible = o[-1] == 1 or o.index(1)<o.index(2)
        assert score == (0 if eligible else -4)
    admissible = {o for o,v in values.items() if 2*v[0]+v[1] == 0}
    ascending = actors
    descending = ascending[::-1]
    stable_weak = {(ascending,0):Q(1,2),(descending,0):Q(1,2)}
    assert payoff_masses(stable_weak,values,n) == ([0]*n,[0]*n)
    print(f"n={n}: {len(orders)} orders; complementarity and initial dual passed")

    seq = []
    for k in range(2,n+1):
        if k > 2:
            # Last stage optimized, so the reverse block is a suffix ending
            # in 1. The next reverse actor is always negative; since sign
            # families have equal weight, forward actor k must always be +2.
            assert all(values[o][k-1] == -2 for o in admissible if o[-1] == 1)
            admissible = {o for o in admissible if o[-1] == 1 or values[o][k-1] == 2}
        assert admissible == {o for o in orders if structure(o,k)}
        reverse = tuple(range(k,n+1)) + tuple(range(k-1,0,-1))
        assert ascending in admissible and reverse in admissible
        assert values[ascending][k:] == values[reverse][k:] == (2,)*(n-k)
        counts = Counter()
        open_count = split_count = 0
        for o in admissible:
            sig = 1 if o[-1] != 1 else -1
            assert values[o][:k] == tuple(sig*g for g in values[ascending][:k])
            for c in range(n+1):
                tight_early = [Q(values[o][i-1],values[ascending][i-1])
                               if i in o[:c] else 0 for i in range(1,k+1)]
                # With zero aggregate early means for tight actors, all
                # these signed consecutive differences must average to 0.
                # They are individually nonnegative and expose exactly the
                # split cuts. A positive split is thus impossible.
                diff = [a-b for a,b in zip(tight_early,tight_early[1:])]
                assert min(diff) >= 0
                assert (sum(diff)>0) == (c in marked(o,k))
                if sum(diff)>0:
                    split_count += 1
                else:
                    law = witness(o,c,k,ascending,reverse,values,n)
                    assert all(p in admissible for p,_ in law)
                    # Earlier faces are exactly the earlier optimal counts.
                    assert all(sum(w*(len(marked(p,h))-len(marked(p,h-1)))
                                   for (p,_), w in law.items()) == 1
                               for h in range(2,k))
                    open_count += 1
            old = marked(o,k-1)
            new = marked(o,k)
            assert old <= new and len(old) == k-2
            count = len(new-old)
            assert count >= 1
            assert (count == 1) == (len(new) == k-1)
            counts[count] += 1
        assert counts[1] > 0
        assert all(o in admissible and len(marked(o,k)-marked(o,k-1)) == 1
                   for o,_ in stable_weak)
        seq.append(1)
        print(f"  core {k}: orders={len(admissible)}, positive cut witnesses={open_count},"
              f" forced cuts={split_count}, new-count histogram={dict(sorted(counts.items()))}, beta=1")
        admissible = {o for o in admissible if len(marked(o,k)-marked(o,k-1)) == 1}
    assert admissible == {ascending,descending}
    assert len(seq) == n-1
    print("  coefficient sequence:", tuple(seq))


def main():
    for n in (map(int,argv[1:]) if len(argv)>1 else (3,4,5)):
        check_chain(n)


if __name__ == "__main__":
    main()
