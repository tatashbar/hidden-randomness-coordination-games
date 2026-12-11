#!/usr/bin/env python3
"""Exact check: two hidden-key choices on a four-player multiscale cut game.

All tests use integer or rational arithmetic. This enumerates one finite chart
at p = 1/3; it does not test any asymptotic statement. Run with Python 3, no
dependencies.

Usage: python3 -I check_radix.py
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product

PLAYERS = tuple(range(4))
TREE = ((0, 1, 2, 3), (0, 1), (2, 3))
LEVEL = (4, 5, 6)
SHIFT = (6, 2, 2)
PARENT_LEVEL = (0, 4, 4)
PATH = ((0, 1), (0, 1), (0, 2), (0, 2))
LEAF_LEVEL = (5, 5, 6, 6)
M = max(LEVEL)
EDGES = {(0, 1): Q(1), (1, 2): Q(1, 4), (2, 3): Q(2)}
P, Q_B = Q(1, 3), Q(2, 3)
ODDS = P / Q_B
ALL = set(PLAYERS)


def cut(s, node=PLAYERS):
    return sum((w for (i, j), w in EDGES.items()
                if i in node and j in node and ((i in s) != (j in s))), Q(0))


def subsets(node):
    return ({i for i, bit in zip(node, flags) if bit}
            for flags in product((0, 1), repeat=len(node)))


def check_graph():
    assert all(cut(s) == cut(ALL - s) and cut(s) > 0
               for s in subsets(PLAYERS) if s and s != ALL)
    masks = list(subsets(PLAYERS))
    for s in masks:
        for t in masks:
            assert cut(s) + cut(t) >= cut(s | t) + cut(s & t)
    # For this undirected symmetric graph, fair independent order coins give
    # each descendant the cut potential restricted to its induced subgraph:
    # every outside cross edge's plus and minus contributions average to zero.
    cuts = tuple(min(cut(s, node) for s in subsets(node) if s and s != set(node))
                 for node in TREE)
    assert cuts == (Q(1, 4), Q(1), Q(2))
    assert cut({0, 1}) == cuts[0]
    assert cut({0}, TREE[1]) == cuts[1] and cut({2}, TREE[2]) == cuts[2]
    h = (cuts[0], max(cuts[:2]), max(cuts[0], cuts[2]))
    found = []
    for m in h:
        k = 0
        while ODDS * 2**k < m:
            k += 1
        found.append(4 + k)
    assert tuple(found) == LEVEL
    print("balanced connected four-player cut; internal cut weights", format_q(cuts))
    print("levels", LEVEL, "; leaf lengths", LEAF_LEVEL)


def format_q(v):
    return "(" + ", ".join(str(x) for x in v) + ")"


def shares(split):
    locations = {}
    for pos in range(1, M + 1):
        holders = [c for c in range(3) if PARENT_LEVEL[c] < pos <= LEVEL[c]]
        assert holders
        assert all(not (set(TREE[a]) <= set(TREE[b])
                       or set(TREE[b]) <= set(TREE[a]))
                   for index, a in enumerate(holders) for b in holders[index + 1:])
        for c in holders:
            locations[c, pos] = (pos, c if split else 0)
    return locations


def offsets(coins):
    root_rank = {i: int(i >= 2) ^ coins[0] for i in PLAYERS}
    rank = [root_rank, {i: i ^ coins[1] for i in (0, 1)},
            {i: (i - 2) ^ coins[2] for i in (2, 3)}]
    order = tuple(sorted(PLAYERS, key=lambda i: (rank[0][i], rank[PATH[i][-1]][i])))
    shift_map = {(i, c): SHIFT[c] * rank[c][i] * (1 << (M - LEVEL[c]))
                 for i in PLAYERS for c in PATH[i]}
    return rank, order, shift_map


def marginal_bad(i, preceding):
    return sum((w if j not in preceding else -w
                for (a, b), w in EDGES.items() if i in (a, b)
                for j in (a + b - i,)), Q(0))


def dyadic_entropy_with_thirds(counts, denom):
    """Return (b,c) for H=b+c log_2(3) for this chart's exact histogram."""
    assert denom and not (denom & (denom - 1))
    bits = denom.bit_length() - 1
    b, c = Q(0), Q(0)
    for count in counts.values():
        mass = Q(count, denom)
        exponent = (count & -count).bit_length() - 1
        odd = count >> exponent
        assert odd in (1, 3)
        b += mass * (bits - exponent)
        if odd == 3:
            c -= mass
    return b, c


def check_design(split):
    locations = shares(split)
    keys = sorted(set(locations.values()))
    U = len(keys)
    assert U == (7 if split else 6)
    transcript = Counter()
    raw_support = [set() for _ in PLAYERS]
    signed = [defaultdict(Q) for _ in PLAYERS]
    reference_num = defaultdict(Q)
    node_num = defaultdict(Q)
    bmass = [Counter() for _ in PLAYERS]
    all_positive_margins = []
    node_costs = [Q(1, 4), Q(1), Q(2)]
    pair_node = {(0, 1): 1, (1, 2): 0, (2, 3): 2}
    denom = 2**(U + len(TREE))
    for coins in product((0, 1), repeat=len(TREE)):
        rank, order, shift_map = offsets(coins)
        key_rows = set()
        preceding = {i: set(order[:order.index(i)]) for i in PLAYERS}
        for digits in product((0, 1), repeat=U):
            hidden = dict(zip(keys, digits))
            local_keys = []
            labels = []
            for i in PLAYERS:
                local = {pos: locations[c, pos] for c in PATH[i]
                         for pos in range(PARENT_LEVEL[c] + 1, LEVEL[c] + 1)}
                assert set(local) == set(range(1, LEAF_LEVEL[i] + 1))
                assert len(set(local.values())) == LEAF_LEVEL[i]
                raw = sum(hidden[key] << (M - pos) for pos, key in local.items())
                label = raw + sum(shift_map[i, c] for c in PATH[i])
                raw_support[i].add(raw)
                labels.append(label)
                local_keys.append(local)
            row = tuple(labels)
            assert len(set(row)) == len(PLAYERS)
            assert tuple(sorted(PLAYERS, key=row.__getitem__)) == order
            transcript[row] += 1
            decoded = {}
            for i, label in enumerate(row):
                raw = label - sum(shift_map[i, c] for c in PATH[i])
                for pos, key in local_keys[i].items():
                    bit = (raw >> (M - pos)) & 1
                    assert bit == hidden[key]
                    assert decoded.setdefault(key, bit) == bit
                bmass[i][label] += 1
                signed[i][label] += marginal_bad(i, preceding[i]) / denom
                total = Q(0)
                for (a, b), w in EDGES.items():
                    if i not in (a, b):
                        continue
                    j = a + b - i
                    c = pair_node[a, b]
                    assert c in PATH[i] and rank[c][i] != rank[c][j]
                    increment = w if rank[c][i] < rank[c][j] else -w
                    total += increment
                    reference_num[i, c, label - shift_map[i, c]] += increment / denom
                    node_num[i, c, label] += increment / denom
                assert total == marginal_bad(i, preceding[i])
            assert set(decoded) == set(keys)
            assert tuple(decoded[key] for key in keys) == digits
            key_rows.add(row)
        # This is a direct conditional decoder test, not an entropy estimate.
        assert len(key_rows) == 2**U
    assert sum(transcript.values()) == denom
    # In this particular chart the joint tuple additionally identifies all
    # order coins, despite nontrivial ambiguity in each player's own label.
    assert len(transcript) == denom and set(transcript.values()) == {1}
    assert all(max(counts.values()) > 1 for counts in bmass)
    assert all(v == 0 for v in reference_num.values())
    for i in PLAYERS:
        assert len(raw_support[i]) == 2**LEAF_LEVEL[i]
        for c in PATH[i]:
            variation = sum(abs(v) for (j, d, _), v in node_num.items()
                            if i == j and c == d)
            assert variation <= Q(2 * SHIFT[c], 2**LEVEL[c]) * node_costs[c]

    # Independent (across players) good-state marginals, with gain exactly 1.
    # Every bad label receives its positive part of rank-order debit plus a
    # uniform strict crumb. Label -1 receives all unused good-state mass.
    debit = []
    good = []
    for i in PLAYERS:
        pos = sum(max(Q(0), v) for v in signed[i].values())
        debit.append(pos)
        assert pos < ODDS
        crumb = (1 - pos / ODDS) / (2 * len(signed[i]))
        gd = {t: max(Q(0), v) / ODDS + crumb for t, v in signed[i].items()}
        gd[-1] = 1 - sum(gd.values())
        assert sum(gd.values()) == 1 and min(gd.values()) > 0
        for t, val in signed[i].items():
            margin = P * gd[t] - Q_B * val
            assert margin > 0
            all_positive_margins.append(margin)
        good.append(gd)

    # Direct least-equilibrium calculation from all-low. Throughout this
    # loop, compute posterior numerator from the transcript rather than
    # relying on the civil order proved above.
    active = [set() for _ in PLAYERS]
    steps = 0
    while True:
        bad_now = [defaultdict(Q) for _ in PLAYERS]
        for row, mult in transcript.items():
            adopters = {i for i in PLAYERS if row[i] in active[i]}
            for i in PLAYERS:
                bad_now[i][row[i]] += Q(mult, denom) * marginal_bad(i, adopters - {i})
        adds = [set(t for t, val in good[i].items()
                    if t not in active[i] and P * val > Q_B * bad_now[i][t])
                for i in PLAYERS]
        if not any(adds):
            break
        for i in PLAYERS:
            active[i].update(adds[i])
        steps += 1
    assert all(active[i] == set(good[i]) for i in PLAYERS)
    assert all(all(t in active[i] for t in bmass[i]) for i in PLAYERS)

    print("keys", U, "; seed bits", U + 3, "; hidden rows", denom,
          "; distinct bad transcripts", len(transcript))
    print("  bad signal supports", tuple(len(counts) for counts in bmass))
    entropy = [dyadic_entropy_with_thirds(counts, denom) for counts in bmass]
    assert entropy == [(Q(89, 16), Q(-3, 32))] * 2 + [(Q(207, 32), Q(-3, 64))] * 2
    coeff_2 = sum(e[0] for e in entropy) - (U + 3)
    coeff_3 = sum(e[1] for e in entropy)
    assert (coeff_2, coeff_3) == (Q(241 if U == 6 else 225, 16), Q(-9, 32))
    print(f"  joint entropy {U + 3} bits; TC = {coeff_2} - {-coeff_3} log2(3) bits")
    print("  positive bad funding debits", format_q(debit))
    print("  minimum unconditional rank-order margin",
          min(all_positive_margins), "; synchronous activation steps", steps)
    return [dict((label, Q(c, denom)) for label, c in counts.items()) for counts in bmass]


def main():
    check_graph()
    same = check_design(False)
    distinct = check_design(True)
    assert same == distinct
    print("PASS: both finite charts, decoding, rank order, and exact adoption")


if __name__ == "__main__":
    main()
