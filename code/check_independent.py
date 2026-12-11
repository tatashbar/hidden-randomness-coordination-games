#!/usr/bin/env python3
"""Independent exact check of the fixed-game trichotomy and the dependence
expansion coefficients of "Hidden Randomness in Coordination Games".

Written from the paper's statements only (Section 3 and the subsection
"An expansion through every diverging term"), not from the other programs.
Standard library only; exact rational arithmetic (fractions) everywhere except
the final entropy figures, which are printed as floats for reading only.
Reads and writes no files; no network.

Usage: python3 -I check_independent.py MODE [args]
  MODE = fixtures | random N SEED NPLAYERS | boundary N SEED NPLAYERS
         | construct | tcformula
"""
from fractions import Fraction as F
from itertools import permutations, combinations, product
import math
import random
import sys


# ---------------------------------------------------------------- exact LP
def lp_max(c, A_ub=(), b_ub=(), A_eq=(), b_eq=()):
    """Maximize c.x subject to A_ub x <= b_ub, A_eq x = b_eq, x >= 0.
    Two-phase dense tableau simplex with Bland's rule, exact Fractions.
    Returns (status, value, x) with status in {'opt','infeasible','unbounded'}."""
    nv = len(c)
    ns = len(A_ub)
    rows, rhs = [], []
    for r, (a, b) in enumerate(zip(A_ub, b_ub)):
        row = [F(x) for x in a] + [F(0)] * ns
        row[nv + r] = F(1)
        rows.append(row)
        rhs.append(F(b))
    for a, b in zip(A_eq, b_eq):
        rows.append([F(x) for x in a] + [F(0)] * ns)
        rhs.append(F(b))
    m = len(rows)
    N = nv + ns
    for i in range(m):
        if rhs[i] < 0:
            rows[i] = [-x for x in rows[i]]
            rhs[i] = -rhs[i]
    T = [rows[i] + [F(1) if j == i else F(0) for j in range(m)] + [rhs[i]]
         for i in range(m)]
    basis = [N + i for i in range(m)]
    tot = N + m

    def pivot(r, col):
        pv = T[r][col]
        T[r] = [x / pv for x in T[r]]
        for i in range(len(T)):
            if i != r and T[i][col] != 0:
                f = T[i][col]
                Ti, Tr = T[i], T[r]
                T[i] = [a - f * b for a, b in zip(Ti, Tr)]
        basis[r] = col

    def run(obj, allowed):
        while True:
            cb = [obj[b] for b in basis]
            enter = None
            for j in allowed:
                if j in basis:
                    continue
                rc = obj[j] - sum(cb[i] * T[i][j] for i in range(len(T)) if T[i][j] != 0)
                if rc > 0:
                    enter = j
                    break
            if enter is None:
                return 'opt'
            best = None
            for i in range(len(T)):
                if T[i][enter] > 0:
                    ratio = T[i][-1] / T[i][enter]
                    key = (ratio, basis[i])
                    if best is None or key < best[0]:
                        best = (key, i)
            if best is None:
                return 'unbounded'
            pivot(best[1], enter)

    obj1 = [F(0)] * N + [F(-1)] * m
    run(obj1, list(range(tot)))
    if sum(T[i][-1] for i in range(len(T)) if basis[i] >= N) > 0:
        return 'infeasible', None, None
    # drive artificials out
    r = 0
    while r < len(T):
        if basis[r] >= N:
            col = next((j for j in range(N) if T[r][j] != 0), None)
            if col is None:
                del T[r]
                del basis[r]
                continue
            pivot(r, col)
        r += 1
    for i in range(len(T)):
        T[i] = T[i][:N] + [T[i][-1]]
    obj2 = [F(x) for x in c] + [F(0)] * ns
    st = run(obj2, list(range(N)))
    if st == 'unbounded':
        return 'unbounded', None, None
    x = [F(0)] * N
    for i, b in enumerate(basis):
        x[b] = T[i][-1]
    return 'opt', sum(F(ci) * xi for ci, xi in zip(c, x[:nv])), x[:nv]


# ---------------------------------------------------------------- games
class Game:
    """Bad-state gains d[(i, mask)] for actor i and set mask of other adopters
    (bit mask over original actor labels); actors is a tuple of labels."""

    def __init__(self, actors, d):
        self.actors = tuple(actors)
        self.d = d

    def gain(self, i, mask):
        return self.d[(i, mask)]

    def orders(self):
        return list(permutations(self.actors))

    def v(self, order):
        out = {}
        m = 0
        for i in order:
            out[i] = self.gain(i, m)
            m |= 1 << i
        return out

    def monotone(self):
        for i in self.actors:
            others = [j for j in self.actors if j != i]
            for k in range(len(others) + 1):
                for A in combinations(others, k):
                    ma = sum(1 << j for j in A)
                    for j in others:
                        if j not in A and self.gain(i, ma) > self.gain(i, ma | (1 << j)):
                            return False
        return True


def mask_of(s):
    return sum(1 << j for j in s)


def maxmin_lottery(g, orders=None, actors=None):
    """max t s.t. sum_pi w_pi v_i(pi) >= t for i in actors. t free (t=tp-tm)."""
    orders = g.orders() if orders is None else orders
    actors = g.actors if actors is None else actors
    if not orders:
        return None, None
    vs = [g.v(o) for o in orders]
    k = len(orders)
    c = [0] * k + [1, -1]
    A_ub = [[-vs[p][i] for p in range(k)] + [1, -1] for i in actors]
    b_ub = [0] * len(actors)
    A_eq = [[1] * k + [0, 0]]
    st, val, x = lp_max(c, A_ub, b_ub, A_eq, [1])
    if st == 'unbounded':  # no actors constrained
        return F(1), None
    return val, dict(zip(orders, x[:k]))


def solve_square(M, b):
    n = len(M)
    A = [list(map(F, row)) + [F(bb)] for row, bb in zip(M, b)]
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] != 0), None)
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [x / p for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [a - f * bb for a, bb in zip(A[r], A[col])]
    return [A[r][n] for r in range(n)]


def lambda_vertices(g):
    """Vertices of {lam >= 0, sum lam = 1, lam.v(pi) <= 0 for all pi}."""
    act = g.actors
    n = len(act)
    vs = [g.v(o) for o in g.orders()]
    cons = [[vv[i] for i in act] for vv in vs]
    cons += [[-1 if a == b else 0 for b in act] for a in act]  # -lam_a <= 0
    cons_u = []
    seen = set()
    for row in cons:
        t = tuple(row)
        if t not in seen and any(t):
            seen.add(t)
            cons_u.append(row)
    verts = set()
    for pick in combinations(range(len(cons_u)), n - 1):
        M = [cons_u[r] for r in pick] + [[1] * n]
        sol = solve_square(M, [0] * (n - 1) + [1])
        if sol is None:
            continue
        if all(sum(a * x for a, x in zip(row, sol)) <= 0 for row in cons_u):
            verts.add(tuple(sol))
    return [dict(zip(act, v)) for v in sorted(verts)]


def closure(g, T0, A):
    """All maximal sequences of zero-gain additions from T0 given A; return
    the set of final sets (the paper claims a single one)."""
    finals = set()
    stack = [0]
    seen = set()
    while stack:
        C = stack.pop()
        if C in seen:
            continue
        seen.add(C)
        ch = [i for i in T0 if not (C >> i) & 1 and g.gain(i, A | C) == 0]
        if not ch:
            finals.add(C)
        for i in ch:
            stack.append(C | (1 << i))
    return finals


def subsets_of(items):
    for k in range(len(items) + 1):
        for s in combinations(items, k):
            yield s


ANOMALIES = []
BOUNDARY_ONLY = False


def recursive_test(g, depth=0, all_lambdas=True):
    """Return set of outcomes over all admissible choices of lambda."""
    if not g.actors:
        return {'bounded'}
    t, w = maxmin_lottery(g)
    if t < 0:
        if depth > 0:
            ANOMALIES.append(('reduced game not weakly feasible', g.actors, g.d))
        return {'impossible'}
    if t > 0:
        return {'bounded'}
    verts = lambda_vertices(g)
    choices = list(verts)
    if verts:
        bary = {i: sum(v[i] for v in verts) / len(verts) for i in g.actors}
        choices.append(bary)
    if not all_lambdas:
        choices = choices[-1:]
    outs = set()
    for lam in choices:
        # claim: every ordered prefix has nonpositive weighted score
        for o in g.orders():
            vv = g.v(o)
            s = F(0)
            for i in o:
                s += lam[i] * vv[i]
                if s > 0:
                    ANOMALIES.append(('positive weighted prefix', g.actors, lam, o))
        T0 = [i for i in g.actors if lam[i] > 0]
        U = [i for i in g.actors if lam[i] == 0]
        clos = {}
        for A in subsets_of(U):
            fin = closure(g, T0, mask_of(A))
            if len(fin) != 1:
                ANOMALIES.append(('closure depends on tie-breaking', g.actors, lam, A))
            clos[mask_of(A)] = max(fin)
        for a in clos:
            for b in clos:
                if a & b == a and clos[a] & clos[b] != clos[a]:
                    ANOMALIES.append(('closure not monotone', g.actors, lam))
        if clos[mask_of(U)] != mask_of(T0):
            # claim: no permutation with all weighted prefix sums zero
            for o in g.orders():
                vv = g.v(o)
                s, allzero = F(0), True
                for i in o:
                    s += lam[i] * vv[i]
                    if s != 0:
                        allzero = False
                if allzero:
                    ANOMALIES.append(('failed closure but an all-zero-prefix order', g.actors, lam, o))
            outs.add('log')
            continue
        d2 = {}
        for i in U:
            others = [j for j in U if j != i]
            for A in subsets_of(others):
                ma = mask_of(A)
                d2[(i, ma)] = g.gain(i, ma | clos[ma])
        g2 = Game(U, d2)
        if not g2.monotone():
            ANOMALIES.append(('reduced game not supermodular', g.actors, lam))
        outs |= recursive_test(g2, depth + 1, all_lambdas)
    return outs


def zs_lottery(g):
    """Direct witness for bounded cost: a lottery in which each actor either has
    strictly positive mean gain or zero realized gain in every supported order.
    Returns (Z0, weights) or None."""
    act = g.actors
    for Z0 in subsets_of(act):
        S = [o for o in g.orders() if all(g.v(o)[i] == 0 for i in Z0)]
        if not S:
            continue
        rest = [i for i in act if i not in Z0]
        if not rest:
            return Z0, {S[0]: F(1)}
        t, w = maxmin_lottery(g, S, rest)
        if t is not None and t > 0:
            return Z0, w
    return None


# ------------------------------------------------- dependence expansion LPs
def expansion(g, max_stages=None):
    """Cut-path polytope P^0: variables y[(pi,k)] >= 0, k = 0..n, sum = 1,
    early_i = sum_{pos_i < k} y v_i >= 0, late_i = sum_{pos_i >= k} y v_i >= 0.
    Internal gap (pi,k), 1 <= k <= n-1, is forced on a face if y[(pi,k)] = 0
    throughout it. Returns list of beta_j."""
    n = len(g.actors)
    orders = g.orders()
    var = [(o, k) for o in orders for k in range(n + 1)]
    idx = {x: j for j, x in enumerate(var)}
    vs = {o: g.v(o) for o in orders}
    A_ub, b_ub = [], []
    for i in g.actors:
        early = [0] * len(var)
        late = [0] * len(var)
        for (o, k), j in idx.items():
            if o.index(i) < k:
                early[j] = -vs[o][i]
            else:
                late[j] = -vs[o][i]
        A_ub += [early, late]
        b_ub += [0, 0]
    A_eq = [[1] * len(var)]
    b_eq = [1]
    gaps = [(o, k) for o in orders for k in range(1, n)]
    marked = set()
    betas = []
    stages = 0
    while True:
        # A gap is open iff some feasible point gives it positive mass.
        # Maximize the sum over still-undecided gaps; every gap positive at the
        # optimum is open; if the optimum is zero all undecided gaps are forced.
        undecided = set(gaps)
        forced = set()
        while undecided:
            c = [0] * len(var)
            for gp in undecided:
                c[idx[gp]] = 1
            st, val, x = lp_max(c, A_ub, b_ub, A_eq, b_eq)
            assert st == 'opt'
            if val == 0:
                forced = set(undecided)
                break
            undecided -= {gp for gp in undecided if x[idx[gp]] > 0}
        assert marked <= forced
        new = forced - marked
        if not new:
            break
        cnt = {}
        for (o, k) in new:
            cnt[o] = cnt.get(o, 0) + 1
        cvec = [0] * len(var)
        for (o, k), j in idx.items():
            cvec[j] = cnt.get(o, 0)
        st, val, _ = lp_max([-x for x in cvec], A_ub, b_ub, A_eq, b_eq)
        assert st == 'opt'
        beta = -val
        betas.append(beta)
        A_eq = A_eq + [cvec]
        b_eq = b_eq + [beta]
        marked = forced
        stages += 1
        if max_stages and stages >= max_stages:
            break
    return betas


# ------------------------------------------------------------ fixtures
def game_from(n, fn):
    d = {}
    for i in range(n):
        others = [j for j in range(n) if j != i]
        for A in subsets_of(others):
            d[(i, mask_of(A))] = F(fn(i, set(A)))
    return Game(range(n), d)


def fixtures():
    out = {}
    # paper's sharp chain (Section "Sharp examples"), actors 1..n -> 0..n-1
    def chain(n):
        def fn(i, A):
            a = i + 1
            before = {j + 1 for j in A}
            if a == 1:
                return 1 if len(before) == n - 1 else -1
            if a == n:
                return 2 if before else -2
            return 2 if (a - 1) in before else -2
        return game_from(n, fn)
    out['chain2'] = chain(2)
    out['chain3'] = chain(3)
    out['chain4'] = chain(4)
    # email-game coordination: -1 alone, +1 with the other
    out['email2'] = game_from(2, lambda i, A: 1 if A else -1)
    # strict two-player coordination: -1 alone, +3 with the other
    out['strict2'] = game_from(2, lambda i, A: 3 if A else -1)
    # risk-dominated: -1 alone, +1/2 with the other
    out['riskdom2'] = game_from(2, lambda i, A: F(1, 2) if A else -1)
    # zero-gain deletion: actor 0 gains 0 if actor 1 present, -1 otherwise;
    # actors 1,2 strict coordination among themselves (bounded after deletion)
    out['delete3'] = game_from(3, lambda i, A: (0 if 1 in A else -1) if i == 0
                               else (3 if (3 - i) in A else -1))
    # same, but deleted actor needs both others: still zero
    out['delete3b'] = game_from(3, lambda i, A: (0 if {1, 2} <= A else -1) if i == 0
                                else (3 if (3 - i) in A else -1))
    # gate games (gain tables as documented in check_classification.py;
    # actors A,C,D -> 0,1,2), used only as test input
    for kname, k in (('gate_half', F(1, 2)), ('gate_zero', F(0))):
        def gfn(i, A, k=k):
            if i == 0:
                return -1 + (1 in A)
            if i == 1:
                return -1 + 2 * (2 in A)
            return -1 + 2 * (1 in A) + k * (0 in A)
        out[kname] = game_from(3, gfn)
    out['cycle3'] = game_from(3, lambda i, A: 1 if len(A) == 2 else
                              (0 if (i - 1) % 3 in A else (F(-1, 2) if (i + 1) % 3 in A else -1)))
    return out


def label(outs):
    return '/'.join(sorted(outs))


def report_game(name, g, do_beta=True):
    assert g.monotone(), name
    outs = recursive_test(g)
    zs = zs_lottery(g)
    line = f"{name}: test={label(outs)}; direct bounded witness={'yes' if zs else 'no'}"
    if do_beta and 'impossible' not in outs:
        b = expansion(g)
        line += f"; betas={tuple(str(x) for x in b)}"
    print(line)
    return outs, zs


def mode_fixtures():
    for name, g in fixtures().items():
        report_game(name, g, do_beta=(len(g.actors) <= 4)); sys.stdout.flush()
    # fractional example of check_tc_coefficient.py (game from its documented
    # gains) and the example of check_iterated.py, recomputed by our LP
    A_, B_ = 2, 1

    def tc_fn(i, A):
        A1 = {j + 1 for j in A}
        a = i + 1
        if a == 1:
            return B_ if {2, 3} <= A1 else -A_
        if a == 2:
            return A_ if 1 in A1 else -B_
        return 0 if 2 in A1 else -1
    g = game_from(3, tc_fn)
    report_game('fractional3', g)

    def it_fn(i, A):
        A1 = {j + 1 for j in A}
        a = i + 1
        if a == 1:
            return 1 if {2, 3} <= A1 else -1
        if a == 2:
            return 2 if 1 in A1 else -2
        return 2 if 2 in A1 else (1 if 1 in A1 else -2)
    g = game_from(3, it_fn)
    report_game('iterated3', g)
    print("anomalies:", ANOMALIES if ANOMALIES else "none")


def random_game(n, rng, hi=4):
    """Random monotone integer gain table: empty-set gain in {-2,-1,0}, then
    nonnegative increments (ties likely) as others join, capped at hi."""
    d = {}
    for i in range(n):
        others = [j for j in range(n) if j != i]
        for k in range(len(others) + 1):
            for A in combinations(others, k):
                ma = mask_of(A)
                if not A:
                    d[(i, ma)] = F(rng.choice([-2, -1, -1, 0]))
                    continue
                floor = max(d[(i, ma & ~(1 << j))] for j in A)
                d[(i, ma)] = F(min(hi, floor + rng.choice([0, 0, 1, 1, 2, 3])))
    return Game(range(n), d)


def mode_random(N, seed, n):
    rng = random.Random(seed)
    tally = {}
    conflicts = []
    depth_viol = []
    t = 0
    while t < N:
        g = random_game(n, rng)
        if BOUNDARY_ONLY:
            tt, _ = maxmin_lottery(g)
            if tt != 0:
                continue
        t += 1
        outs = recursive_test(g)
        zs = zs_lottery(g)
        key = label(outs)
        tally[key] = tally.get(key, 0) + 1
        if len(outs) > 1:
            conflicts.append(('lambda-dependent outcome', key, g.d))
        if 'impossible' in outs:
            continue
        b = expansion(g)
        pos = sum(1 for x in b if x > 0)
        if pos > n - 1:
            depth_viol.append(g.d)
        b0 = b[0] if b else F(0)
        if ('bounded' in outs) != (zs is not None):
            conflicts.append(('test vs direct witness', key, bool(zs), g.d))
        if ('bounded' in outs) != (b0 == 0):
            conflicts.append(('test vs beta_0', key, [str(x) for x in b], g.d))
        if b0 == 0 and any(x > 0 for x in b):
            conflicts.append(('beta_0=0 but later beta>0', [str(x) for x in b], g.d))
        tag = (key, tuple(str(x) for x in b))
        tally[tag] = tally.get(tag, 0) + 1
    print(f"random n={n} N={N} seed={seed}")
    for k, v in sorted(tally.items(), key=lambda kv: str(kv[0])):
        print("  ", k, v)
    print("  conflicts:", conflicts if conflicts else "none")
    print("  depth > n-1:", depth_viol if depth_viol else "none")
    print("  anomalies:", ANOMALIES if ANOMALIES else "none")


# ------------------------------------------- explicit signal constructions
def check_signal(g, bad, p):
    """Fund with independent good-state marginals (good gain exactly 1) and run
    the least-equilibrium iteration exactly. Returns True if every bad label is
    active at the least equilibrium."""
    q = 1 - p
    act = g.actors
    # signed bad mass at activation for each label (others with lower label active)
    signed = {i: {} for i in act}
    for tup, pr in bad.items():
        for i in act:
            m = mask_of([j for j in act if tup[j] < tup[i]])
            signed[i][tup[i]] = signed[i].get(tup[i], F(0)) + pr * g.gain(i, m)
    good = {}
    for i in act:
        debit = sum(max(F(0), -q * s) for s in signed[i].values())
        if debit >= p:
            return False, None
        spare = p - debit
        crumb = spare / (2 * len(signed[i]))
        gd = {t: max(F(0), -q * s) + crumb for t, s in signed[i].items()}
        gd['g'] = p - sum(gd.values())  # good-only type (mass in units of p)
        good[i] = gd  # these are joint masses p*P_G(T_i=t)
    # exact iteration from all-low
    active = {i: set() for i in act}
    steps = 0
    while True:
        add = {}
        for i in act:
            badgain = {}
            for tup, pr in bad.items():
                m = mask_of([j for j in act if j != i and tup[j] in active[j]])
                badgain[tup[i]] = badgain.get(tup[i], F(0)) + pr * g.gain(i, m)
            add[i] = {t for t, gm in good[i].items()
                      if t not in active[i] and gm + q * badgain.get(t, F(0)) > 0}
        if not any(add.values()):
            break
        for i in act:
            active[i] |= add[i]
        steps += 1
    ok = all(set(signed[i]) <= active[i] for i in act)
    return ok, steps


def entropy(ps):
    return -sum(float(x) * math.log2(float(x)) for x in ps if x > 0)


def geometric_construction(g, w, rho, T):
    """Seed Z=(pi,S): pi ~ w, S two-sided geometric ratio rho truncated |S|<=T.
    Label of actor i: S + position of i in pi. Returns bad law and H(Z)."""
    sw = {s: rho ** abs(s) for s in range(-T, T + 1)}
    tot = sum(sw.values())
    bad = {}
    seed = []
    for o, wo in w.items():
        if wo == 0:
            continue
        for s, ws in sw.items():
            pr = wo * ws / tot
            seed.append(pr)
            tup = [None] * len(g.actors)
            for pos, i in enumerate(o):
                tup[i] = s + pos
            bad[tuple(tup)] = bad.get(tuple(tup), F(0)) + pr
    return bad, entropy(seed)


def uniform_construction(g, w, K):
    """Seed (pi,S), S uniform on 1..K, label S+pos (paper's sufficiency proof)."""
    bad = {}
    seed = []
    for o, wo in w.items():
        if wo == 0:
            continue
        for s in range(1, K + 1):
            pr = wo / K
            seed.append(pr)
            tup = [None] * len(g.actors)
            for pos, i in enumerate(o):
                tup[i] = s + pos
            bad[tuple(tup)] = bad.get(tuple(tup), F(0)) + pr
    return bad, entropy(seed)


def mode_construct():
    fx = fixtures()
    # bounded games: fixed-slope two-sided geometric seed, depth grows with log(1/p)
    for name in ('strict2', 'delete3', 'delete3b'):
        g = fx[name]
        Z0, w = zs_lottery(g)
        print(f"{name}: direct witness zero-actors={Z0}, lottery="
              f"{ {''.join(map(str, o)): str(x) for o, x in w.items() if x} }")
        rho = F(9, 10)
        for e in (4, 8, 12, 16, 20):
            p = F(1, 2 ** e)
            T = 1
            while True:
                bad, H = geometric_construction(g, w, rho, T)
                ok, steps = check_signal(g, bad, p)
                if ok or T > 400:
                    break
                T += 2
            print(f"   p=2^-{e}: truncation |S|<={T}, full bad adoption at least eq={ok}, "
                  f"steps={steps}, H(seed)={H:.4f} bits")
    # logarithmic games: uniform S on 1..K with K ~ C/r (paper's sufficiency proof)
    for name in ('email2', 'chain3'):
        g = fx[name]
        t, w = maxmin_lottery(g)
        print(f"{name}: weak lottery mean min {t}; support "
              f"{ {''.join(map(str, o)): str(x) for o, x in w.items() if x} }")
        for e in (4, 6, 8):
            p = F(1, 2 ** e)
            K = 2
            while True:
                bad, H = uniform_construction(g, w, K)
                ok, steps = check_signal(g, bad, p)
                if ok or K > 2 ** (e + 6):
                    break
                K *= 2
            print(f"   p=2^-{e}: K={K}, full bad adoption={ok}, H(seed)={H:.3f} bits, "
                  f"log2(1/p)={e}")
        # same game with a fixed-slope geometric seed must fail as p falls
        rho = F(9, 10)
        for e in (4, 8, 12):
            p = F(1, 2 ** e)
            res = []
            for T in (5, 21, 61):
                bad, H = geometric_construction(g, w, rho, T)
                ok, _ = check_signal(g, bad, p)
                res.append((T, ok))
            print(f"   geometric rho=9/10 at p=2^-{e}: {res}")
    print("anomalies:", ANOMALIES if ANOMALIES else "none")


def mode_tcformula():
    """Evaluate the TC of the 5/3 signal of check_tc_coefficient.py from its law
    (ranks only), to test the formula that program prints."""
    for m in (4, 17, 64, 256):
        bad = {}
        for s in range(1, m + 1):
            for t in range(m + 3, 2 * m + 3):
                bad[(s, s + 1, t)] = bad.get((s, s + 1, t), F(0)) + F(1, 3 * m * m)
            bad[(s + 2, s, s + 1)] = bad.get((s + 2, s, s + 1), F(0)) + F(2, 3 * m)
        marg = [{}, {}, {}]
        for tup, pr in bad.items():
            for i in range(3):
                marg[i][tup[i]] = marg[i].get(tup[i], F(0)) + pr
        tc = sum(entropy(mm.values()) for mm in marg) - entropy(bad.values())
        formula = 5 / 3 * math.log2(m) + (math.log2(3) + 2 * math.log2(1.5)) / m
        print(f"M={m}: TC from law={tc:.12f}; printed formula={formula:.12f}; diff={tc-formula:.2e}")


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'fixtures'
    if mode == 'fixtures':
        mode_fixtures()
    elif mode in ('random', 'boundary'):
        BOUNDARY_ONLY = (mode == 'boundary')
        mode_random(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif mode == 'construct':
        mode_construct()
    elif mode == 'tcformula':
        mode_tcformula()
