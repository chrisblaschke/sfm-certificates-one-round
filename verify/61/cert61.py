"""Audit 61: independent implementation of report 58's base-membership,
pinned-SFM and symmetric global-min-cut certificates, with exact LP checks
against ALL consistent competitors.

Construction (re-implemented from the report's prose only):
  node(P, D, y): y in B(h_node), h_node(X) = h(P u X) - h(P) on ground D.
    |D|<=2: query h(P), h(P u {a}) for a in D, h(P u D).
    |D|>=3: write y=(u+w)/2 with u,w in faces of dim <= ceil(dim B / 2)
            (found by exact vertex enumeration of K = B cap (2y - B)),
            for each endpoint: maximal tight chain, query chain values,
            recurse on blocks with minors.
"""
import itertools, math, random, sys, time
from fractions import Fraction as F
from lib61 import *


def lift(mask, ground):
    out = 0
    for k, e in enumerate(ground):
        if mask >> k & 1:
            out |= 1 << e
    return out


def local_table(h, P, ground):
    k = len(ground)
    return [h[P | lift(X, ground)] - h[P] for X in range(1 << k)]


def xsum(x, S):
    return sum((x[i] for i in bits(S)), F(0))


def tight(hn, k, x):
    return [S for S in range(1 << k) if xsum(x, S) == hn[S]]


def max_chain(hn, k, x):
    T = tight(hn, k, x)
    full = (1 << k) - 1
    check(0 in T and full in T, "chain ends not tight")
    C = 0
    chain = [0]
    while C != full:
        cand = [S for S in T if S & C == C and S != C]
        S = min(cand, key=popcount)
        chain.append(S)
        C = S
    return chain


def face_dim(hn, k, x):
    return k - (len(max_chain(hn, k, x)) - 1)


def base_dim(hn, k):
    # affine dimension of B(hn) via greedy vertices of all orders
    verts = []
    seen = set()
    for order in itertools.permutations(range(k)):
        v = tuple(greedy_vertex(hn, k, order))
        if v not in seen:
            seen.add(v)
            verts.append(v)
    if len(verts) == 1:
        return 0
    v0 = verts[0]
    rows = [[a - b for a, b in zip(v, v0)] for v in verts[1:]]
    return rank_exact(rows)


def rank_exact(rows):
    M = [list(r) for r in rows]
    rk = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = None
        for r in range(rk, len(M)):
            if M[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for r in range(len(M)):
            if r != rk and M[r][c] != 0:
                fac = M[r][c] / M[rk][c]
                M[r] = [a - fac * b for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk


STATS = {"vertex_hits": 0, "trivial": 0, "nodes": 0}


def midpoint(hn, k, y):
    """return (u, w) with y=(u+w)/2, both in B(hn), face dims <= ceil(d/2)."""
    d = base_dim(hn, k)
    target = (d + 1) // 2
    if face_dim(hn, k, y) <= target:
        STATS["trivial"] += 1
        return y, y, d
    full = (1 << k) - 1
    rows = []
    for S in range(1, full):
        r = [F(-1) if S >> i & 1 else F(0) for i in range(k)]
        rows.append((hn[S], r))
        r2 = [F(1) if S >> i & 1 else F(0) for i in range(k)]
        rows.append((hn[S] - 2 * xsum(y, S), r2))
    eq = [(-hn[full], [F(1)] * k)]
    V = vertices(rows, eq, k)
    check(V is not None and len(V) > 0, "K empty/unbounded")
    best = None
    for x in V:
        z = [2 * yi - xi for yi, xi in zip(y, x)]
        check(in_base(x, hn, k) and in_base(z, hn, k), "vertex outside B")
        a, b = face_dim(hn, k, x), face_dim(hn, k, z)
        if max(a, b) <= target:
            best = (x, z)
            break
    check(best is not None, f"NO midpoint split at vertices of K (k={k}, d={d})")
    STATS["vertex_hits"] += 1
    return best[0], best[1], d


def node(h, P, ground, y, Q, maxdepth=[0], depth=0):
    STATS["nodes"] += 1
    maxdepth[0] = max(maxdepth[0], depth)
    k = len(ground)
    Q.add(P)
    Q.add(P | lift((1 << k) - 1, ground))
    if k <= 2:
        for e in ground:
            Q.add(P | 1 << e)
        return
    hn = local_table(h, P, ground)
    check(in_base(y, hn, k), "node point not in base polytope")
    u, w, d = midpoint(hn, k, y)
    a = (k) // 2  # ceil((k-1)/2)
    for x in (u, w):
        chain = max_chain(hn, k, x)
        check(face_dim(hn, k, x) <= a, "endpoint face dim exceeds ceil((m-1)/2)")
        for C in chain:
            Q.add(P | lift(C, ground))
        for i in range(1, len(chain)):
            Dmask = chain[i] & ~chain[i - 1]
            sub = [ground[j] for j in range(k) if Dmask >> j & 1]
            yi = [x[j] for j in range(k) if Dmask >> j & 1]
            node(h, P | lift(chain[i - 1], ground), sub, yi, Q, maxdepth, depth + 1)


def base_cert(h, m, b):
    Q = set()
    md = [0]
    node(h, 0, list(range(m)), list(b), Q, md)
    return Q, md[0]


def verify_base(h, m, b, Q):
    comp = Competitors(h, m, Q)
    full = (1 << m) - 1
    check(full in Q, "E not queried")
    for S in range(1, full):
        st, val = comp.min_linear({S: F(1)}, const=-xsum(b, S))
        if st != "opt" or val < 0:
            return False
    return True


# ------------------------------------------------------------ SFM witness

def sfm_witness(h, m):
    """b in B(h) maximizing sum min(0,b_i); vars (b_0..b_{m-1}, t_0..t_{m-1})."""
    full = (1 << m) - 1
    nv = 2 * m
    rows = []
    for S in range(1, full):
        r = [F(0)] * nv
        for i in bits(S):
            r[i] = F(-1)
        rows.append((h[S] - h[0], r))
    for i in range(m):
        r = [F(0)] * nv
        r[m + i] = F(-1)
        rows.append((F(0), r))  # t_i <= 0
        r = [F(0)] * nv
        r[i] = F(1)
        r[m + i] = F(-1)
        rows.append((F(0), r))  # t_i <= b_i
    eq = [(-(h[full] - h[0]), [F(1)] * m + [F(0)] * m)]
    x = lp_max_point([F(0)] * m + [F(1)] * m, rows, eq)
    check(x is not None, "witness LP failed")
    b = x[:m]
    val = sum(min(F(0), v) for v in b)
    mn = min(h[S] - h[0] for S in range(1 << m))
    check(val == mn, f"Edmonds min-max fails: {val} vs {mn}")
    check(in_base(b, [v - h[0] for v in h], m), "witness not in base")
    return b


def sfm_cert(h, m):
    """certificate for unconstrained min of h (h(0) arbitrary)."""
    hn = [v - h[0] for v in h]
    b = sfm_witness(h, m)
    Q, md = base_cert(hn, m, b)
    Smin = min(range(1 << m), key=lambda S: h[S])
    Q = set(Q) | {0, Smin}
    return Q, h[Smin], Smin


def verify_min(h, m, Q, val, symmetric=False, nontrivial=False):
    comp = Competitors(h, m, Q, symmetric=symmetric)
    full = (1 << m) - 1
    for S in range(1 << m):
        if nontrivial and (S == 0 or S == full):
            continue
        if symmetric and S != comp.rep[S]:
            continue
        st, v = comp.min_linear({S: F(1)})
        if st != "opt" or v < val:
            return False, S
    return True, None


# --------------------------------------------- pinned and symmetric cert

def pinned_cert(f, n, L, R):
    """queries certifying min_{X subset free} f(L u X), free = V - L - R."""
    full = (1 << n) - 1
    free = [i for i in range(n) if not ((L | R) >> i & 1)]
    k = len(free)
    hl = local_table(f, L, free)  # normalized pinned function
    Q = {L}
    if k == 0:
        return Q, L
    b = sfm_witness(hl, k)
    Qb, _ = base_cert(hl, k, b)
    # node() lifts with P=0 relative to local ground indices; re-lift into V
    for X in Qb:
        Q.add(L | lift(X, free))
    Xmin = min(range(1 << k), key=lambda X: hl[X])
    Smin = L | lift(Xmin, free)
    Q.add(Smin)
    return Q, Smin


def projection(f, n, U):
    """f_U(T) for T subset U as dict, with an optimal lift."""
    val, arg = {}, {}
    for S in range(1 << n):
        T = S & U
        if T not in val or f[S] < val[T]:
            val[T], arg[T] = f[S], S
    return val, arg


def symmetric_cert(f, n):
    full = (1 << n) - 1
    lam = min(f[S] for S in range(1, full))
    Sstar = min(range(1, full), key=lambda S: f[S])
    Q = {0, Sstar}
    if lam == 0:
        return Q, lam
    U = full
    rounds = 0
    while popcount(U) > 1:
        rounds += 1
        val, arg = projection(f, n, U)
        H = max((T for T in val if T & U == T), key=lambda T: val[T])
        if 2 * popcount(H) < popcount(U):
            H = U & ~H
        check(val[H] == max(val.values()), "H not maximal")
        check(H != 0 and H != U, "H trivial")
        q, _ = pinned_cert(f, n, H, U & ~H)
        Q |= q
        for v in bits(H):
            Q.add(arg[H & ~(1 << v)])
        # isolating certificates
        Ul = list(bits(U))
        kb = math.ceil(math.log2(len(Ul)))
        shores = []
        for j in range(kb):
            Lj = 0
            for c, u in enumerate(Ul):
                if c >> j & 1:
                    Lj |= 1 << u
            check(Lj != 0 and Lj != U, "empty bit class")
            q, Sj = pinned_cert(f, n, Lj, U & ~Lj)
            Q |= q
            shores.append(Sj)
        cells = []
        for u in Ul:
            Pv = full
            for Sj in shores:
                Pv &= Sj if Sj >> u & 1 else full & ~Sj
            check(Pv & U == 1 << u, "cell meets other terminals")
            cells.append(Pv)
            q, Sv = pinned_cert(f, n, 1 << u, full & ~Pv)
            check(f[Sv] == val[1 << u], "cell min != projected singleton value")
            Q |= q
        for a, b in itertools.combinations(cells, 2):
            check(a & b == 0, "cells overlap")
        U = U & ~H
    check(rounds <= math.ceil(math.log2(n)), "too many halving rounds")
    return Q, lam
