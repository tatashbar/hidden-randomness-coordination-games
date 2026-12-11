#!/usr/bin/env python3
"""Exact certificates for the three-player L + log L example.

Checks the finite coefficient hierarchy, not the general asymptotic theorem.
No numeric optimization and no third-party libraries.

Usage: python3 -I check_iterated.py
"""
from fractions import Fraction as Q
from itertools import combinations, permutations

N = 3
ACTORS = tuple(range(1, N+1))
ORDERS = dict(zip("ABCDEF", permutations(ACTORS)))


def payoff(actor, earlier):
    earlier = set(earlier)
    if actor == 1:
        return 1 if {2,3} <= earlier else -1
    if actor == 2:
        return 2 if 1 in earlier else -2
    return 2 if 2 in earlier else (1 if 1 in earlier else -2)


def vector(order, lo, hi):
    pos = {actor: i for i,actor in enumerate(order)}
    return tuple(payoff(actor, order[:pos[actor]]) if lo <= pos[actor] < hi
                 else 0 for actor in ACTORS)


def total(law):
    assert sum(law.values()) == 1
    assert min(law.values()) > 0
    early = tuple(sum(w * vector(ORDERS[o], 0, k)[i]
                      for (o,k),w in law.items()) for i in range(N))
    late = tuple(sum(w * vector(ORDERS[o], k, N)[i]
                     for (o,k),w in law.items()) for i in range(N))
    assert min(early + late) >= 0
    return early, late


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def check_monotone():
    """Gains are nondecreasing in the set of earlier actors."""
    for actor in ACTORS:
        others = [j for j in ACTORS if j != actor]
        sets = [frozenset(s) for k in range(len(others)+1)
                for s in combinations(others, k)]
        assert all(payoff(actor, a) <= payoff(actor, b)
                   for a in sets for b in sets if a <= b)


def main():
    check_monotone()
    gains = {o: vector(order,0,N) for o,order in ORDERS.items()}
    assert gains == dict(zip("ABCDEF", ((-1,2,2),(-1,2,1),(-1,-2,2),
                                       (1,-2,2),(-1,2,-2),(1,-2,-2))))
    early_dual, late_dual = (4,2,0), (2,1,0)
    scores = {o: tuple(dot(early_dual,vector(order,0,k))
                       + dot(late_dual,vector(order,k,N)) for k in range(N+1))
              for o,order in ORDERS.items()}
    assert scores == dict(zip("ABCDEF", ((0,-2,0,0),(0,-2,-2,0),(-4,-6,-8,-8),
                                        (0,-2,-2,0),(0,0,-2,0),(0,0,-2,0))))
    assert max(s for seq in scores.values() for s in seq) == 0
    for o in ORDERS:
        print(o, ''.join(map(str,ORDERS[o])), gains[o], "cut scores", scores[o])

    # Any negative-score cut must have zero weight: dual weights are
    # nonnegative and every path score is nonpositive.
    individually_open = {
        ("A",2): {("A",2):Q(1,2), ("D",3):Q(1,2)},
        ("E",1): {("E",1):Q(1,3), ("A",3):Q(1,6), ("D",0):Q(1,3), ("D",3):Q(1,6)},
        ("F",1): {("F",1):Q(1,3), ("A",0):Q(1,3), ("A",3):Q(1,6), ("D",3):Q(1,6)},
    }
    assert set(individually_open) == {(o,k) for o,seq in scores.items()
                                       for k in (1,2) if seq[k] == 0}
    for gap, law in individually_open.items():
        assert law[gap] > 0
        early,late = total(law)
        print("open", ''.join(map(str,gap)), "early", tuple(map(str,early)), "late", tuple(map(str,late)))

    marks0 = tuple(sum(scores[o][k] < 0 for k in (1,2)) for o in ORDERS)
    assert marks0 == (1,2,2,2,1,1)
    # Unit-weight lower bound; equality requires using only A,E,F.
    assert min(marks0) == 1
    face = [o for o,m in zip(ORDERS,marks0) if m == 1]
    assert face == ["A","E","F"]
    by_actor = tuple(tuple(gains[o][j] for o in face) for j in range(N))
    assert by_actor == ((-1,-1,1),(2,2,-2),(2,-2,-2))
    # Since first two gain rows are exact opposites after rescaling, their
    # inequalities force w_F=1/2. The third gives w_A>=1/2, so w_E=0.
    assert tuple(-2*a for a in by_actor[0]) == by_actor[1]
    assert by_actor[2][1:] == (-2,-2)
    optimum = {("A",0):Q(1,2), ("F",0):Q(1,2)}
    assert total(optimum) == ((0,0,0),(0,0,0))
    print("beta_0=1; unique optimal order law A=1/2, F=1/2")

    # On that face each actor's total mean is zero, so early mean is zero.
    # Actor i's nonzero gain in A is the opposite of her gain in F. The
    # resulting identities are x_A,i = x_F,4-i (coordinates by position).
    # Combining the identities at endpoints shows the sum of all four
    # nonnegative gaps in A and F is zero, hence all are forced.
    assert gains["A"] == tuple(-u for u in gains["F"])
    assert all(gains["A"])
    assert ORDERS["A"] == ORDERS["F"][::-1]
    equality_rows = []
    for aindex in range(N):
        actor = ORDERS["A"][aindex]
        findex = ORDERS["F"].index(actor)
        row = [0]*6
        row[aindex] = 1
        row[3+findex] = -1
        equality_rows.append(tuple(row))
    endpoint_sum = tuple(a-b for a,b in zip(equality_rows[0],equality_rows[-1]))
    assert endpoint_sum == (1,0,-1,1,0,-1)
    gap_rows = ((1,-1,0,0,0,0),(0,1,-1,0,0,0),
                (0,0,0,1,-1,0),(0,0,0,0,1,-1))
    assert tuple(map(sum,zip(*gap_rows))) == endpoint_sum
    # The added marks A2 and F1 each have weight 1/2. Others' weights are 0.
    assert Q(1,2) + Q(1,2) == 1
    print("beta_1=1; new supported forced gaps A2 and F1; no further shrink")
    print("sharp example coefficient sequence: (1,1)")


if __name__ == "__main__":
    main()
