"""Shared exact helpers for audit 61 (independent of scratch/58).

Set functions are lists indexed by bitmask, values are Fraction.
LPs are solved by cddlib in exact GMP rational arithmetic (pycddlib, cdd.gmp),
and every lower bound used is re-verified here from the returned dual vector
with Fraction arithmetic, so no claim rests on cddlib alone.
"""
from fractions import Fraction as F
import itertools, random
import cdd
import cdd.gmp as G


def check(cond, msg="check failed"):
    if not cond:
        raise RuntimeError(msg)


def popcount(x):
    return bin(x).count("1")


def bits(x):
    i = 0
    while x:
        if x & 1:
            yield i
        x >>= 1
        i += 1


def is_submodular(f, n):
    N = 1 << n
    for S in range(N):
        for i in range(n):
            if S >> i & 1:
                continue
            for j in range(i + 1, n):
                if S >> j & 1:
                    continue
                if f[S | 1 << i] + f[S | 1 << j] < f[S] + f[S | 1 << i | 1 << j]:
                    return False
    return True


def is_symmetric(f, n):
    full = (1 << n) - 1
    return all(f[S] == f[full ^ S] for S in range(1 << n))


def greedy_vertex(h, n, order):
    x = [F(0)] * n
    S = 0
    for i in order:
        x[i] = h[S | 1 << i] - h[S]
        S |= 1 << i
    return x


def in_base(x, h, n):
    full = (1 << n) - 1
    if sum(x) != h[full] - h[0]:
        return False
    for S in range(1 << n):
        if sum(x[i] for i in bits(S)) > h[S] - h[0]:
            return False
    return True


# ---------------------------------------------------------------- exact LP

def lp_min(c0, c, rows):
    """minimize c0 + c.x subject to r0 + r.x >= 0 for (r0, r) in rows, x free.
    Returns ('opt', value) with value re-verified by an exact dual check,
    or ('unbounded', None). Raises if infeasible (cannot happen in our uses:
    the true function is always feasible)."""
    nv = len(c)
    if nv == 0:
        for r0, r in rows:
            check(r0 >= 0, "infeasible constant row")
        return ("opt", F(c0))
    arr = [[F(r0)] + [F(v) for v in r] for (r0, r) in rows]
    mat = G.matrix_from_array(arr, rep_type=cdd.RepType.INEQUALITY)
    mat.obj_type = cdd.LPObjType.MIN
    mat.obj_func = tuple([F(c0)] + [F(v) for v in c])
    lp = G.linprog_from_matrix(mat)
    G.linprog_solve(lp)
    st = lp.status
    if st == cdd.LPStatusType.OPTIMAL:
        val = F(lp.obj_value)
        # exact dual verification: lambda >= 0, sum lambda_r * r = c,
        # then c0 + c.x = c0 + sum lambda_r (r.x) >= c0 - sum lambda_r r0
        lam = {}
        for idx, v in lp.dual_solution:
            lam[idx] = -F(v)  # cddlib reports MIN duals with flipped sign
        comb = [F(0)] * nv
        const = F(0)
        for idx, v in lam.items():
            check(v >= 0, "negative dual")
            r0, r = rows[idx]
            for k in range(nv):
                comb[k] += v * r[k]
            const += v * r0
        check(all(comb[k] == F(c[k]) for k in range(nv)), "dual does not reproduce objective")
        bound = F(c0) - const
        check(bound == val, "dual bound != primal value")
        # primal feasibility of returned point
        x = [F(v) for v in lp.primal_solution]
        for r0, r in rows:
            check(r0 + sum(r[k] * x[k] for k in range(nv)) >= 0, "primal infeasible")
        check(F(c0) + sum(F(c[k]) * x[k] for k in range(nv)) == val, "primal value mismatch")
        return ("opt", val)
    if st == cdd.LPStatusType.DUAL_INCONSISTENT or st == cdd.LPStatusType.STRUC_DUAL_INCONSISTENT:
        return ("unbounded", None)
    raise RuntimeError(f"LP status {st}")


def lp_max_point(c, rows, eqrows=()):
    """maximize c.x s.t. rows (r0 + r.x >= 0) and eqrows (r0 + r.x == 0); return exact optimal x."""
    nv = len(c)
    arr = [[F(r0)] + [F(v) for v in r] for (r0, r) in list(eqrows) + list(rows)]
    mat = G.matrix_from_array(arr, rep_type=cdd.RepType.INEQUALITY)
    mat.lin_set = frozenset(range(len(eqrows)))
    mat.obj_type = cdd.LPObjType.MAX
    mat.obj_func = tuple([F(0)] + [F(v) for v in c])
    lp = G.linprog_from_matrix(mat)
    G.linprog_solve(lp)
    if lp.status != cdd.LPStatusType.OPTIMAL:
        return None
    return [F(v) for v in lp.primal_solution]


def vertices(rows, eqrows, nv):
    """exact vertex enumeration of {x: rows >= 0, eqrows == 0} (bounded)."""
    arr = [[F(r0)] + [F(v) for v in r] for (r0, r) in list(eqrows) + list(rows)]
    mat = G.matrix_from_array(arr, rep_type=cdd.RepType.INEQUALITY)
    mat.lin_set = frozenset(range(len(eqrows)))
    poly = G.polyhedron_from_matrix(mat)
    gen = G.copy_generators(poly)
    out = []
    for i, row in enumerate(gen.array):
        if i in gen.lin_set:
            return None  # a line: unbounded (should not happen)
        if row[0] == 0:
            return None  # ray
        out.append([F(v) / F(row[0]) for v in row[1:]])
    return out


# ------------------------------------------------- competitor LP checks

def squares(n):
    N = 1 << n
    out = []
    for S in range(N):
        for i in range(n):
            if S >> i & 1:
                continue
            for j in range(i + 1, n):
                if S >> j & 1:
                    continue
                out.append((S | 1 << i, S | 1 << j, S, S | 1 << i | 1 << j))
    return out


class Competitors:
    """All normalized submodular h' (optionally symmetric) agreeing with f on Q."""

    def __init__(self, f, n, Q, symmetric=False):
        self.n = n
        full = (1 << n) - 1
        self.full = full
        rep = {}
        for S in range(1 << n):
            r = S
            if symmetric:
                r = min(S, full ^ S)
            rep[S] = r
        self.rep = rep
        known = {}
        known[rep[0]] = f[0]
        for S in Q:
            known[rep[S]] = f[S]
        self.known = known
        free = sorted(set(rep.values()) - set(known))
        self.idx = {r: k for k, r in enumerate(free)}
        self.nv = len(free)
        rows = []
        for a, b, c, d in squares(n):
            r0 = F(0)
            r = [F(0)] * self.nv
            for S, s in ((a, 1), (b, 1), (c, -1), (d, -1)):
                R = rep[S]
                if R in known:
                    r0 += s * known[R]
                else:
                    r[self.idx[R]] += s
            if any(r):
                rows.append((r0, r))
            else:
                check(r0 >= 0, "queried values themselves violate submodularity")
        self.rows = rows

    def min_linear(self, coeffs, const=F(0)):
        """min over competitors of const + sum_S coeffs[S] * h'(S)."""
        c0 = F(const)
        c = [F(0)] * self.nv
        for S, a in coeffs.items():
            R = self.rep[S]
            if R in self.known:
                c0 += a * self.known[R]
            else:
                c[self.idx[R]] += a
        return lp_min(c0, c, self.rows)


def rand_frac(rng, lo, hi, den=1):
    return F(rng.randint(lo * den, hi * den), den)
