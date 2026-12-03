"""Run exact certificate tests. usage: python run_cert.py SEED NMAX TRIALS"""
import sys, time, random, itertools, math
from fractions import Fraction as F
from lib61 import *
from cert61 import *

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 6
TRIALS = int(sys.argv[3]) if len(sys.argv) > 3 else 300
rng = random.Random(seed)
t0 = time.time()

# ------------------------------------------------------------- families

def coverage(m):
    U = rng.randint(1, 6)
    sets = [rng.sample(range(U), rng.randint(0, U)) for _ in range(m)]
    w = [rand_frac(rng, 0, 9, rng.choice([1, 3, 7])) for _ in range(U)]
    return [sum((w[u] for u in set().union(*[set(sets[i]) for i in bits(S)])), F(0)) if S else F(0)
            for S in range(1 << m)]


def concave_mod(m):
    w = [rand_frac(rng, 0, 5) for _ in range(m)]
    lines = [(rand_frac(rng, 0, 6, 2), rand_frac(rng, 0, 9)) for _ in range(rng.randint(1, 4))]
    # phi(t) = min over lines (slope*t + icpt), concave; shift so phi(0)=0
    phi = lambda t: min(a * t + c for a, c in lines)
    p0 = phi(F(0))
    return [phi(sum((w[i] for i in bits(S)), F(0))) - p0 for S in range(1 << m)]


def dicut(m):
    w = {}
    for u in range(m):
        for v in range(m):
            if u != v and rng.random() < 0.5:
                w[u, v] = rand_frac(rng, 1, 9, rng.choice([1, 2, 5]))
    return [sum((c for (u, v), c in w.items() if S >> u & 1 and not S >> v & 1), F(0)) for S in range(1 << m)]


def matroid(m):
    if rng.random() < 0.5:
        r = rng.randint(0, m)
        return [F(min(popcount(S), r)) for S in range(1 << m)]
    parts = [rng.randrange(3) for _ in range(m)]
    caps = [rng.randint(0, 2) for _ in range(3)]
    return [F(sum(min(caps[p], sum(1 for i in bits(S) if parts[i] == p)) for p in range(3)))
            for S in range(1 << m)]


def lp_extreme(m, symmetric=False):
    """a vertex of {normalized (symmetric) submodular h, -K <= h <= K}."""
    n = m
    full = (1 << n) - 1
    rep = {S: (min(S, full ^ S) if symmetric else S) for S in range(1 << n)}
    free = sorted(set(rep.values()) - {0})
    idx = {r: k for k, r in enumerate(free)}
    nv = len(free)
    rows = []
    for a, b, c, d in squares(n):
        r = [F(0)] * nv
        for S, s in ((a, 1), (b, 1), (c, -1), (d, -1)):
            if rep[S] != 0:
                r[idx[rep[S]]] += s
        if any(r):
            rows.append((F(0), r))
    K = F(rng.randint(2, 6))
    lo = F(0) if symmetric else -K
    for k in range(nv):
        r = [F(0)] * nv
        r[k] = F(1)
        rows.append((-lo, r))
        r = [F(0)] * nv
        r[k] = F(-1)
        rows.append((K, r))
    c = [F(rng.randint(-9, 9)) for _ in range(nv)]
    x = lp_max_point(c, rows)
    check(x is not None, "extreme LP failed")
    h = [F(0)] * (1 << n)
    for S in range(1 << n):
        if rep[S] != 0:
            h[S] = x[idx[rep[S]]]
    return h


def plus(a, b, wa=F(1), wb=F(1)):
    return [wa * x + wb * y for x, y in zip(a, b)]


def modular(m):
    w = [rand_frac(rng, -6, 6, rng.choice([1, 3])) for _ in range(m)]
    return [sum((w[i] for i in bits(S)), F(0)) for S in range(1 << m)]


def random_submod(m):
    kind = rng.choice(["cov", "conc", "dicut", "mat", "lpx", "sum", "huge", "zero", "mod"])
    if kind == "cov":
        h = coverage(m)
    elif kind == "conc":
        h = concave_mod(m)
    elif kind == "dicut":
        h = dicut(m)
    elif kind == "mat":
        h = matroid(m)
    elif kind == "lpx":
        h = lp_extreme(m)
    elif kind == "sum":
        h = plus(coverage(m), lp_extreme(m))
    elif kind == "huge":
        h = plus(dicut(m), coverage(m), F(10) ** 30, F(1, 10 ** 12))
    elif kind == "zero":
        h = [F(0)] * (1 << m)
    else:
        h = [F(0)] * (1 << m)
    if rng.random() < 0.6 or kind == "mod":
        h = plus(h, modular(m))
    check(is_submodular(h, m), f"generator {kind} not submodular")
    return kind, h


def sym_hypergraph(n, huge=False):
    full = (1 << n) - 1
    edges = []
    for _ in range(rng.randint(0, 2 * n)):
        e = 0
        size = rng.randint(2, n)
        for v in rng.sample(range(n), size):
            e |= 1 << v
        w = F(10) ** rng.choice([0, 40]) if huge else rand_frac(rng, 1, 5, rng.choice([1, 2]))
        edges.append((e, w))
    return [sum((w for e, w in edges if (S & e) and (e & ~S)), F(0)) for S in range(1 << n)]


def symmetrize(h, n):
    full = (1 << n) - 1
    return [h[S] + h[full ^ S] - h[full] - h[0] for S in range(1 << n)]


def random_sym(n):
    kind = rng.choice(["hyp", "hyp", "huge", "graph", "disc", "Vedge", "zero", "symz", "lpx", "card"])
    full = (1 << n) - 1
    if kind == "hyp":
        f = sym_hypergraph(n)
    elif kind == "huge":
        f = sym_hypergraph(n, huge=True)
    elif kind == "graph":
        w = {(u, v): rand_frac(rng, 0, 4) for u in range(n) for v in range(u + 1, n)}
        f = [sum((c for (u, v), c in w.items() if (S >> u & 1) != (S >> v & 1)), F(0)) for S in range(1 << n)]
    elif kind == "disc":
        k = rng.randint(1, n - 1)
        A = sum(1 << i for i in rng.sample(range(n), k))
        f1 = sym_hypergraph(n)
        # keep only edges inside A or inside complement: rebuild
        edges = []
        for _ in range(n):
            side = A if rng.random() < .5 else full & ~A
            vs = list(bits(side))
            if len(vs) >= 2:
                e = sum(1 << v for v in rng.sample(vs, rng.randint(2, len(vs))))
                edges.append((e, rand_frac(rng, 1, 5)))
        f = [sum((w for e, w in edges if (S & e) and (e & ~S)), F(0)) for S in range(1 << n)]
    elif kind == "Vedge":
        f = [F(0) if S in (0, full) else F(1) for S in range(1 << n)]
    elif kind == "zero":
        f = [F(0)] * (1 << n)
    elif kind == "symz":
        f = symmetrize(random_submod(n)[1], n)
    elif kind == "lpx":
        f = lp_extreme(n, symmetric=True)
    else:
        phi = rng.choice([lambda a, b: F(min(a, b)), lambda a, b: F(a * b), lambda a, b: F(min(a, b, 2))])
        f = [phi(popcount(S), n - popcount(S)) for S in range(1 << n)]
    check(is_submodular(f, n) and is_symmetric(f, n) and f[0] == 0, f"sym gen {kind} bad")
    return kind, f


# ------------------------------------------------------------------ runs
rows = []
nb = ns = nsym = 0
worst = {}
NEG = {'base_tried': 0, 'base_rejected': 0, 'sym_tried': 0, 'sym_rejected': 0}
for _ in range(TRIALS):
    phase = rng.random()
    if phase < 0.55:
        m = rng.randint(1, NMAX)
        kind, h = random_submod(m)
        hn = [v - h[0] for v in h]
        # random point of B(hn)
        verts = [greedy_vertex(hn, m, rng.sample(range(m), m)) for _ in range(rng.randint(1, 4))]
        wts = [F(rng.randint(1, 5)) for _ in verts]
        tot = sum(wts)
        b = [sum(w * v[i] for w, v in zip(wts, verts)) / tot for i in range(m)]
        Q, md = base_cert(hn, m, b)
        ok = verify_base(hn, m, b, Q)
        check(ok, f"BASE CERT FAILED kind={kind} m={m} b={b} h={h}")
        nb += 1
        drop = [S for S in Q if S not in (0, (1 << m) - 1)]
        if drop and rng.random() < 0.3:
            Qd = set(Q) - {rng.choice(drop)}
            NEG["base_tried"] += 1
            NEG["base_rejected"] += (not verify_base(hn, m, b, Qd))
        worst.setdefault(("base", m), 0)
        worst[("base", m)] = max(worst[("base", m)], len(Q))
        # SFM certificate on the same function
        Q2, val, Smin = sfm_cert(h, m)
        ok, S = verify_min(h, m, Q2, val)
        check(ok, f"SFM CERT FAILED kind={kind} m={m} S={S} h={h}")
        ns += 1
        worst.setdefault(("sfm", m), 0)
        worst[("sfm", m)] = max(worst[("sfm", m)], len(Q2))
    else:
        n = rng.randint(2, NMAX)
        kind, f = random_sym(n)
        Q, lam = symmetric_cert(f, n)
        ok, S = verify_min(f, n, Q, lam, symmetric=True, nontrivial=True)
        check(ok, f"SYM CERT FAILED kind={kind} n={n} S={S} f={f}")
        # the certificate must also contain a minimizer
        check(any(f[S] == lam and S not in (0, (1 << n) - 1) for S in Q), "no minimizer queried")
        nsym += 1
        drop = [S for S in Q if S not in (0, (1 << n) - 1)]
        if drop and rng.random() < 0.3:
            Qd = set(Q) - {rng.choice(drop)}
            NEG["sym_tried"] += 1
            NEG["sym_rejected"] += (not verify_min(f, n, Qd, lam, symmetric=True, nontrivial=True)[0])
        worst.setdefault(("sym", n), 0)
        worst[("sym", n)] = max(worst[("sym", n)], len(Q))

print(f"seed={seed} NMAX={NMAX} base={nb} sfm={ns} sym={nsym} time={time.time()-t0:.0f}s")
print("STATS", STATS)
print("NEGATIVE CONTROL (one query dropped)", NEG)
for k in sorted(worst):
    kind, m = k
    print(f"  {kind:4s} m={m}: max |Q| = {worst[k]}  (2^m = {1 << m})")
print("ALL PASSED")
