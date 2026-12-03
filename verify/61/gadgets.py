"""Audit 61: exact checks of report 58's one-round gadgets and parity identities.
usage: python gadgets.py [part]
Integer arithmetic throughout; s-t minimum cuts by Lawler's hypergraph expansion
with exact integer max flow (networkx)."""
import itertools, math, random, sys, time
from fractions import Fraction as F
from math import comb
import networkx as nx


def check(c, msg="check failed"):
    if not c:
        raise RuntimeError(msg)


def cutval(edges, S):
    """edges: list of frozensets; S: set."""
    return sum(1 for e in edges if (e & S) and (e - S))


def st_min(edges, nodes, s, t):
    """min number of hyperedges cut by a set containing s and not t (unit weights)."""
    G = nx.DiGraph()
    INF = len(edges) + 1
    for k, e in enumerate(edges):
        a, b = ("i", k), ("o", k)
        G.add_edge(a, b, capacity=1)
        for v in e:
            G.add_edge(v, a, capacity=INF)
            G.add_edge(b, v, capacity=INF)
    val, _ = nx.maximum_flow(G, s, t)
    return val


def check_three_cut(edges, nodes, Aset, Bset, z, name):
    """Verify: every cut other than the three cluster cuts costs > max(u,v);
    return (u, v, min cut value)."""
    edges = [frozenset(e) for e in edges]
    check(len(set(edges)) == len(edges), f"{name}: not simple")
    u = cutval(edges, Aset)
    v = cutval(edges, {z})
    w = cutval(edges, Aset | {z})
    check(w == u + v, f"{name}: A+z cut != u+v")
    a0 = min(Aset)
    b0 = min(Bset)
    other = min(min(st_min(edges, nodes, a0, y) for y in Aset - {a0}),
                min(st_min(edges, nodes, b0, y) for y in Bset - {b0}))
    return u, v, other


# ------------------------------------------------------------ even gadget

def even_gadget(m, d, bitsx, S, L):
    """bitsx: dict d-subset(tuple) -> 0/1. Returns edges, nodes, Aset, Bset, z, p, x."""
    data = list(range(m))
    A0 = list(range(m, m + L))
    B0 = list(range(m + L, m + 2 * L))
    z = m + 2 * L
    alice = [frozenset(T) for T, x in bitsx.items() if x]
    # Bob's advice: D(T) for 1<=|T|<d
    D = lambda T: sum(1 for e in alice if set(T) <= e)
    p = sum((-1) ** (len(T) + 1) * D(T) for k in range(1, d) for T in itertools.combinations(S, k))
    x = bitsx[tuple(S)]
    bob = []
    for P in (A0, B0):
        bob += [frozenset(c) for c in itertools.combinations(P, d)]
    for v in data:
        P = A0 if v in S else B0
        bob += [frozenset((v,) + c) for c in itertools.combinations(P, d - 1)]
    bob.append(frozenset(A0[:d // 2] + B0[:d - d // 2]))
    bob.append(frozenset(A0[1:d // 2 + 1] + B0[1:d - d // 2 + 1]))
    zc = list(itertools.islice(itertools.combinations(B0, d - 1), p + 1))
    check(len(zc) == p + 1, "no room for z edges")
    bob += [frozenset((z,) + c) for c in zc]
    check(not (set(alice) & set(bob)), "Alice/Bob edges overlap")
    edges = alice + bob
    nodes = list(range(z + 1))
    Aset = set(S) | set(A0)
    Bset = (set(data) - set(S)) | set(B0)
    return edges, nodes, Aset, Bset, z, p, x


def run_even(m, d, L, trials, rng):
    subsets = list(itertools.combinations(range(m), d))
    for _ in range(trials):
        bitsx = {T: rng.randint(0, 1) for T in subsets}
        S = rng.choice(subsets)
        edges, nodes, Aset, Bset, z, p, x = even_gadget(m, d, bitsx, S, L)
        check(all(len(e) == d for e in edges), "not d-uniform")
        u, v, other = check_three_cut(edges, nodes, Aset, Bset, z, "even")
        check(u == 2 + p - 2 * x and v == p + 1, f"u,v formula wrong u={u} v={v} p={p} x={x}")
        check(u != v and u >= 1 and v >= 1, "tie or zero")
        check((u < v) == (x == 1), "bit not decoded")
        check(other > max(u, v), f"cheap other cut {other} vs {u},{v}")
    return True


# ------------------------------------------------------------- odd gadget

def odd_gadget(m, d, words, S, pos, L):
    r = d + 1
    b = int(math.floor(math.log2(m)))
    data = list(range(m))
    markers = list(range(m, 3 * m))
    base = 3 * m
    A0 = list(range(base, base + L))
    B0 = list(range(base + L, base + 2 * L))
    z = base + 2 * L
    alice = []
    for T, xT in words.items():
        check(0 <= xT < 2 ** b and 2 * xT <= 2 * m, "word range")
        for j in range(2 * xT):
            alice.append(frozenset(T + (markers[j],)))
    D = lambda T: sum(1 for e in alice if set(T) <= e)
    p = sum((-1) ** (len(T) + 1) * D(T) for k in range(1, d) for T in itertools.combinations(S, k))
    xS = words[tuple(S)]
    # prefix: bits of xS above pos; h = prefix, 1 at pos, zeros below
    h = (xS >> (pos + 1) << (pos + 1)) | (1 << pos)
    bit = xS >> pos & 1
    v = 3 + p - 2 * h
    if v <= 0:
        check(bit == 0, "v<=0 but bit is 1")
        return None
    bob = []
    for P in (A0, B0):
        bob += [frozenset(c) for c in itertools.combinations(P, r)]
    for w in data + markers:
        P = A0 if w in S else B0
        bob += [frozenset((w,) + c) for c in itertools.combinations(P, r - 1)]
    bob.append(frozenset(A0[:r // 2] + B0[:r - r // 2]))
    bob.append(frozenset(A0[1:r // 2 + 1] + B0[1:r - r // 2 + 1]))
    zc = list(itertools.islice(itertools.combinations(B0, r - 1), v))
    check(len(zc) == v, "no room for z edges")
    bob += [frozenset((z,) + c) for c in zc]
    check(not (set(alice) & set(bob)), "Alice/Bob edges overlap")
    edges = alice + bob
    nodes = list(range(z + 1))
    Aset = set(S) | set(A0)
    Bset = (set(data) - set(S)) | set(markers) | set(B0)
    return edges, nodes, Aset, Bset, z, p, xS, h, bit, v


def run_odd(m, d, L, trials, rng):
    b = int(math.floor(math.log2(m)))
    subsets = list(itertools.combinations(range(m), d))
    used = skipped = 0
    for _ in range(trials):
        words = {T: rng.randrange(2 ** b) for T in subsets}
        S = rng.choice(subsets)
        pos = rng.randrange(b)
        out = odd_gadget(m, d, words, S, pos, L)
        if out is None:
            skipped += 1
            continue
        edges, nodes, Aset, Bset, z, p, xS, h, bit, v = out
        check(all(len(e) == d + 1 for e in edges), "not r-uniform")
        u, vv, other = check_three_cut(edges, nodes, Aset, Bset, z, "odd")
        check(vv == v and u == 2 + p - 2 * xS, f"odd formula u={u} p={p} x={xS}")
        check(u != v and u >= 1, "tie")
        check((u < v) == (bit == 1), "odd bit not decoded")
        check(other > max(u, v), f"odd cheap other cut {other} vs {u},{v}")
        used += 1
    return used, skipped


# -------------------------------------------------------- brute force x-check

def brute_three(edges, nodes, Aset, z):
    """brute-force all cuts (n<=24): unique optimum up to complement?"""
    n = len(nodes)
    import numpy as np
    masks = np.arange(1 << (n - 1), dtype=np.uint64)  # vertex n-1 always outside
    cost = np.zeros(masks.shape, dtype=np.int64)
    for e in edges:
        em = np.uint64(sum(1 << v for v in e))
        inter = masks & em
        cost += ((inter != 0) & (inter != em)).astype(np.int64)
    cost[0] = 10 ** 9
    best = cost.min()
    arg = np.flatnonzero(cost == best)
    return int(best), [int(a) for a in arg]


# ----------------------------------------------------- degree / coefficients

def moebius(fv, n):
    c = list(fv)
    for i in range(n):
        for S in range(1 << n):
            if S >> i & 1:
                c[S] -= c[S ^ (1 << i)]
    return c


def run_degree(rng, trials=300):
    for _ in range(trials):
        n = rng.randint(2, 8)
        r = rng.randint(2, n)
        edges = []
        for _ in range(rng.randint(1, 12)):
            k = rng.randint(2, r)
            e = sum(1 << v for v in rng.sample(range(n), k))
            edges.append((e, F(rng.randint(-10 ** 6, 10 ** 6), rng.randint(1, 97))))
        fv = [sum((w for e, w in edges if (S & e) and (e & ~S)), F(0)) for S in range(1 << n)]
        c = moebius(fv, n)
        dmax = 2 * (r // 2)
        for S in range(1 << n):
            if bin(S).count("1") > dmax:
                check(c[S] == 0, "degree exceeds 2 floor(r/2)")
        if r % 2 == 0:
            for S in range(1 << n):
                if bin(S).count("1") == r:
                    check(c[S] == -2 * sum((w for e, w in edges if e == S), F(0)), "top coeff != -2w")
        # interpolation from sets of size <= dmax reproduces f
        small = [S for S in range(1 << n) if bin(S).count("1") <= dmax]
        csm = {S: c[S] for S in small}
        for S in range(1 << n):
            val = sum((csm[T] for T in small if T & S == T), F(0))
            check(val == fv[S], "low-degree interpolation fails")
    return True


def run_colorful(rng, trials=200):
    """repair G1: e_d(W u {b}) link counts from induced counts by inclusion-exclusion."""
    for _ in range(trials):
        n = rng.randint(4, 9)
        d = rng.choice([2, 4]) if n >= 5 else 2
        E = [frozenset(T) for T in itertools.combinations(range(n), d) if rng.random() < .5]
        ed = lambda X: sum(1 for e in E if e <= X)
        W = frozenset(rng.sample(range(n), d - 1))
        rest = [v for v in range(n) if v not in W]
        B = frozenset(v for v in rest if rng.random() < .5)
        val = sum((-1) ** (len(W) - k) * ed(frozenset(J) | B)
                  for k in range(len(W) + 1) for J in itertools.combinations(sorted(W), k))
        truth = sum(1 for b in B if (W | {b}) in E)
        check(val == truth, "colorful identity fails")
    return True


# ------------------------------------------------------ unrestricted rank

def DZ_terms(Z, n):
    """signed edges V-U for U subset Z: dict edge->sign."""
    V = (1 << n) - 1
    out = {}
    Zl = [i for i in range(n) if Z >> i & 1]
    for k in range(len(Zl) + 1):
        for U in itertools.combinations(Zl, k):
            Um = sum(1 << i for i in U)
            e = V & ~Um
            out[e] = out.get(e, 0) + (-1) ** (len(Zl) - k)
    return out


def hcut(edges, S):
    return sum(1 for e in edges if (S & e) and (e & ~S))


def run_unrestricted(n, roots):
    """roots: list of root vertices; A,B partition the rest. Shore version."""
    V = (1 << n) - 1
    nonroot = [i for i in range(n) if i not in roots]
    Rm = sum(1 << i for i in roots)
    count = 0
    for k in range(1, len(nonroot)):
        for Al in itertools.combinations(nonroot, k):
            A = sum(1 << i for i in Al)
            B = V & ~A & ~Rm
            # D_A - D_B
            tot = {}
            for e, s in DZ_terms(A, n).items():
                tot[e] = tot.get(e, 0) + s
            for e, s in DZ_terms(B, n).items():
                tot[e] = tot.get(e, 0) - s
            H0 = [e for e, s in tot.items() if s > 0]
            H1 = [e for e, s in tot.items() if s < 0]
            check(all(abs(s) <= 1 for s in tot.values()), "multiplicity >1")
            check(all(bin(e).count("1") >= 2 for e in H0 + H1), "edge too small")
            T = 2 ** (bin(A).count("1") - 1) + 2 ** (bin(B).count("1") - 1) - 1
            if len(roots) == 1:
                check(len(H0) == T and len(H1) == T, f"T count {len(H0)},{len(H1)} vs {T}")
            internal = []
            for Z in (A, B):
                Zl = [i for i in range(n) if Z >> i & 1]
                for kk in range(2, len(Zl) + 1):
                    for U in itertools.combinations(Zl, kk):
                        internal.append(sum(1 << i for i in U))
            G0 = H0 + internal
            G1 = H1 + internal
            check(len(set(G0)) == len(G0) and len(set(G1)) == len(G1), "not simple")
            c0 = [hcut(G0, S) for S in range(1 << n)]
            c1 = [hcut(G1, S) for S in range(1 << n)]
            diff = {S for S in range(1, V) if c0[S] != c1[S]}
            check(diff == {A, B, V & ~A, V & ~B}, f"tables differ elsewhere {sorted(diff)}")
            for c, opt in ((c0, A), (c1, B)):
                mn = min(c[S] for S in range(1, V))
                arg = {S for S in range(1, V) if c[S] == mn}
                check(arg == {opt, V & ~opt}, "optimum not unique up to complement")
                check(mn > 0, "zero optimum")
            count += 1
    return count


def run_unrestricted_value(n):
    V = (1 << n) - 1
    nonroot = list(range(1, n))
    count = 0
    for k in range(2, n - 1):
        for Al in itertools.combinations(nonroot, k):
            A = sum(1 << i for i in Al)
            tot = DZ_terms(A, n)
            H0 = [e for e, s in tot.items() if s > 0]
            H1 = [e for e, s in tot.items() if s < 0]
            Tp = 2 ** (k - 1)
            check(len(H0) == Tp and len(H1) == Tp, f"T' count {len(H0)} {len(H1)} {Tp}")
            internal = [sum(1 << i for i in U) for kk in range(2, k + 1) for U in itertools.combinations(Al, kk)]
            G0, G1 = H0 + internal, H1 + internal
            check(len(set(G0)) == len(G0) and len(set(G1)) == len(G1), "not simple")
            c0 = [hcut(G0, S) for S in range(1 << n)]
            c1 = [hcut(G1, S) for S in range(1 << n)]
            diff = {S for S in range(1, V) if c0[S] != c1[S]}
            check(diff == {A, V & ~A}, "value tables differ elsewhere")
            m0 = min(c0[S] for S in range(1, V))
            m1 = min(c1[S] for S in range(1, V))
            check(m0 != m1, "values equal")
            check({m0, m1} == {Tp - 1, Tp}, f"values {m0},{m1} vs {Tp}")
            count += 1
    check(count == 2 ** (n - 1) - n - 1, f"admissible count {count}")
    return count


def run_kset(n, k):
    """disjoint k-sets A,B among n-1 nonroots; all other vertices roots."""
    V = (1 << n) - 1
    cnt = 0
    for Al in itertools.combinations(range(1, n), k):
        rest = [i for i in range(1, n) if i not in Al]
        for Bl in itertools.combinations(rest, k):
            A = sum(1 << i for i in Al)
            B = sum(1 << i for i in Bl)
            tot = {}
            for e, s in DZ_terms(A, n).items():
                tot[e] = tot.get(e, 0) + s
            for e, s in DZ_terms(B, n).items():
                tot[e] = tot.get(e, 0) - s
            H0 = [e for e, s in tot.items() if s > 0]
            H1 = [e for e, s in tot.items() if s < 0]
            internal = [sum(1 << i for i in U) for Z in (Al, Bl) for kk in range(2, k + 1)
                        for U in itertools.combinations(Z, kk)]
            G0, G1 = H0 + internal, H1 + internal
            check(len(G0) == 3 * 2 ** k - 2 * k - 3 and len(G1) == len(G0), f"edge count {len(G0)}")
            for c, opt in (([hcut(G0, S) for S in range(1 << n)], A), ([hcut(G1, S) for S in range(1 << n)], B)):
                mn = min(c[S] for S in range(1, V))
                check(mn == 2 ** k - 2, f"opt {mn}")
                check({S for S in range(1, V) if c[S] == mn} == {opt, V & ~opt}, "not unique")
            cnt += 1
    return cnt


if __name__ == "__main__":
    rng = random.Random(61)
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    if part in ("all", "poly"):
        run_degree(rng)
        run_colorful(rng)
        print("degree/top-coefficient/interpolation + colorful identity: PASS")
    if part in ("all", "unres"):
        for n in (5, 7):
            print(f"unrestricted shore n={n}: {run_unrestricted(n, [0])} partitions PASS")
        for n in (5, 7):
            print(f"unrestricted value n={n}: {run_unrestricted_value(n)} sets PASS")
        for n in (6, 8):
            print(f"unrestricted shore even n={n} two roots: {run_unrestricted(n, [0, 1])} PASS")
        for n, k in ((6, 2), (7, 2), (7, 3)):
            print(f"k-set variant n={n} k={k}: {run_kset(n, k)} pairs PASS")
    if part in ("all", "L"):
        for d in (2, 4, 6):
            for m in range(d, 200):
                L = 4 * d * m + 4
                check(comb(L - 1, d - 1) > d * comb(m - 1, d - 1) + 4, f"even L room fails d={d} m={m}")
        for d in (2, 4):
            for m in range(d + 1, 200):
                # smallest L with binom(L-1,d) > 2md binom(m-1,d-1)+4m+6; check L = O(m)
                L = d + 1
                while comb(L - 1, d) <= 2 * m * d * comb(m - 1, d - 1) + 4 * m + 6:
                    L += 1
                check(L <= 8 * d * m + 8, f"odd L not linear d={d} m={m} L={L}")
        print("pool-size inequalities: PASS (even: L=4dm+4, d=2,4,6, m<200; odd: minimal L <= 8dm+8)")
    if part in ("all", "even"):
        run_even(3, 2, 4 * 2 * 3 + 4, 6, rng)
        run_even(4, 2, 4 * 2 * 4 + 4, 4, rng)
        print("even gadget d=2 at stated L: PASS")
        for m in (4, 5):
            Lmin = 2
            while comb(Lmin - 1, 3) <= 4 * comb(m - 1, 3) + 4:
                Lmin += 1
            run_even(m, 4, Lmin, 6, rng)
            print(f"even gadget d=4 m={m} at minimal L={Lmin}: PASS")
        # brute-force cross check of the s-t method on a tiny instance
        m, d = 3, 2
        Lmin = 2
        while comb(Lmin - 1, 1) <= 2 * comb(m - 1, 1) + 4:
            Lmin += 1
        subsets = list(itertools.combinations(range(m), d))
        combos = [(xs, S) for xs in itertools.product([0, 1], repeat=len(subsets)) for S in subsets]
        for xs, S in rng.sample(combos, 4):
                bitsx = dict(zip(subsets, xs))
                edges, nodes, Aset, Bset, z, p, x = even_gadget(m, d, bitsx, S, Lmin)
                best, arg = brute_three(edges, nodes, Aset, z)
                n = len(nodes)
                Am = sum(1 << v for v in Aset)
                zm = 1 << z
                want = Am if x == 1 else zm
                # vertex n-1 = z is fixed outside, so shores are given as subsets avoiding z
                fullm = (1 << n) - 1
                want_c = want if not (want >> (n - 1) & 1) else fullm & ~want
                check(arg == [want_c], f"brute: optimum not unique / wrong {arg} vs {want_c}")
        print(f"even gadget d=2 m=3 brute force over all 2^(n-1) cuts at L={Lmin} (n={2*Lmin+4}), 4 sampled (input,target) pairs: PASS")
    if part in ("all", "odd"):
        u, s = run_odd(4, 2, None or 14, 10, rng)
        print(f"odd gadget r=3 m=4 (b=2) L=14: {u} decoded, {s} trivially zero: PASS")
        Lm = 3
        while comb(Lm - 1, 2) <= 2 * 5 * 2 * comb(4, 1) + 4 * 5 + 6:
            Lm += 1
        u, s = run_odd(5, 2, Lm, 6, rng)
        print(f"odd gadget r=3 m=5 (b=2) L={Lm}: {u} decoded, {s} trivially zero: PASS")
    if part == "odd4":
        m, d = 5, 4
        Lm = d + 1
        while comb(Lm - 1, d) <= 2 * m * d * comb(m - 1, d - 1) + 4 * m + 6:
            Lm += 1
        u, s = run_odd(m, d, Lm, 4, rng)
        print(f"odd gadget r=5 m={m} (b=2) L={Lm}: {u} decoded, {s} trivially zero: PASS")
    print(f"time {time.time()-t0:.0f}s ALL PASSED")
