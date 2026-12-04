"""Exact (rational arithmetic) infeasibility certificates for the hyperplane-counting
system for partitions of an 8-divisible binary point set of type 3^a 2^b 1^c.

Usage (from the archive directory): python3 -m lib.hyperplane_system_exact n [vmax]
For every admissible type with 7a+3b+c=n and every dimension v with
log2(n+1) <= v <= min(3a+2b+c, vmax) the ten linear equations are tested for a
non-negative solution.  Infeasibility is certified by a Farkas vector y with
y^T A <= 0 and y^T b > 0, which is verified in integer arithmetic.
"""
import sys, math
from fractions import Fraction
from math import gcd

def realizable4(m1, m2):
    n = m1 + 3 * m2
    if n == 0:
        return True
    return (n in (7, 8) or n >= 14) and m1 not in (1, 2) and (m1, m2) not in ((5, 1), (5, 3), (5, 4))

def types(n):
    out = []
    for a in range(n // 7 + 1):
        for b in range((n - 7 * a) // 3 + 1):
            c = n - 7 * a - 3 * b
            if realizable4(c, b):
                out.append((a, b, c))
    return out

def system(a, b, c, v):
    n = 7 * a + 3 * b + c
    kinds = []
    for p in range(a + 1):
        for l in range(b + 1):
            for r in range(c + 1):
                if (p, l, r) == (a, b, c):
                    continue
                S = 7 * p + 3 * (a - p) + 3 * l + (b - l) + r
                if (n - S) % 8 or (c - r) % 2 or (2 * (b - l) + (c - r)) % 4:
                    continue
                if not realizable4(b - l + r, a - p + l):
                    continue
                kinds.append((p, l, r))
    e = lambda k: Fraction(2) ** (v - k) - 1
    rhs = [2 ** v - 1, a * e(3), b * e(2), c * e(1), a * (a - 1) * e(6), a * b * e(5),
           a * c * e(4), b * (b - 1) * e(4), b * c * e(3), c * (c - 1) * e(2)]
    cols = [[1, p, l, r, p * (p - 1), p * l, p * r, l * (l - 1), l * r, r * (r - 1)] for (p, l, r) in kinds]
    return kinds, cols, [Fraction(x) for x in rhs]

def farkas(cols, rhs):
    """Phase-1 simplex in exact arithmetic.  Returns (True, None) if feasible,
    else (False, y) with y^T A_j <= 0 for all columns and y^T b > 0."""
    m = len(rhs)
    N = len(cols)
    sign = [1 if x >= 0 else -1 for x in rhs]
    # tableau rows: [A | I | b], after sign flip so that b >= 0
    T = []
    for i in range(m):
        row = [Fraction(sign[i] * cols[j][i]) for j in range(N)]
        row += [Fraction(1) if k == i else Fraction(0) for k in range(m)]
        row.append(Fraction(sign[i]) * rhs[i])
        T.append(row)
    basis = [N + i for i in range(m)]
    cost = [Fraction(0)] * N + [Fraction(1)] * m
    while True:
        # reduced costs
        cb = [cost[basis[i]] for i in range(m)]
        enter = None
        for j in range(N + m):
            if j in basis:
                continue
            z = sum(cb[i] * T[i][j] for i in range(m))
            if cost[j] - z < 0:
                enter = j
                break  # Bland
        if enter is None:
            break
        best = None
        for i in range(m):
            if T[i][enter] > 0:
                ratio = T[i][-1] / T[i][enter]
                if best is None or ratio < best[0] or (ratio == best[0] and basis[i] < basis[best[1]]):
                    best = (ratio, i)
        i0 = best[1]
        piv = T[i0][enter]
        T[i0] = [x / piv for x in T[i0]]
        for i in range(m):
            if i != i0 and T[i][enter] != 0:
                f = T[i][enter]
                T[i] = [x - f * y for x, y in zip(T[i], T[i0])]
        basis[i0] = enter
    obj = sum(cost[basis[i]] * T[i][-1] for i in range(m))
    if obj == 0:
        x = [Fraction(0)] * N
        for i in range(m):
            if basis[i] < N:
                x[basis[i]] = T[i][-1]
        return True, x
    cb = [cost[basis[i]] for i in range(m)]
    # duals of the sign-flipped system: y'_k = c_B^T B^{-1} e_k = sum_i cb[i] * T[i][N+k]
    yp = [sum(cb[i] * T[i][N + k] for i in range(m)) for k in range(m)]
    y = [sign[k] * yp[k] for k in range(m)]
    return False, y

def integer_feasible(cols, rhs, limit=20000):
    """Exact branch and bound.  Returns True/False (integer solution exists or not)."""
    N = len(cols)
    nodes = [0]
    def rec(bounds):
        nodes[0] += 1
        if nodes[0] > limit:
            raise RuntimeError("node limit")
        m0 = len(rhs)
        ext_cols = [list(c) + [0] * len(bounds) for c in cols]
        ext_rhs = list(rhs) + [bd[2] for bd in bounds]
        for k, (j, kind, val) in enumerate(bounds):
            ext_cols[j][m0 + k] = 1
        for k, (j, kind, val) in enumerate(bounds):
            sl = [0] * (m0 + len(bounds))
            sl[m0 + k] = 1 if kind == "<=" else -1
            ext_cols.append(sl)
        feas, x = farkas(ext_cols, ext_rhs)
        if not feas:
            return False
        for j in range(N):
            if x[j].denominator != 1:
                fl = x[j].numerator // x[j].denominator
                return rec(bounds + [(j, "<=", fl)]) or rec(bounds + [(j, ">=", fl + 1)])
        return True
    return rec([])

def verify(cols, rhs, y):
    den = 1
    for q in y:
        den = den * q.denominator // gcd(den, q.denominator)
    yi = [int(q * den) for q in y]
    ok = all(sum(yi[i] * col[i] for i in range(len(yi))) <= 0 for col in cols)
    bsum = sum(yi[i] * rhs[i] for i in range(len(yi)))
    return ok and bsum > 0

def main():
    n = int(sys.argv[1])
    V = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    excluded, lp_feasible = [], []
    for (a, b, c) in types(n):
        vmin = math.ceil(math.log2(n + 1))
        vmax = min(3 * a + 2 * b + c, V)
        status = "excluded"
        for v in range(vmin, vmax + 1):
            kinds, cols, rhs = system(a, b, c, v)
            if not kinds or any(x < 0 for x in rhs):
                continue
            feas, y = farkas(cols, rhs)
            if feas:
                status = "lp_feasible at v=%d" % v
                break
            assert verify(cols, rhs, y)
        (excluded if status == "excluded" else lp_feasible).append(((a, b, c), status))
    print(n, "types", len(types(n)), "excluded (exact LP certificates)", len(excluded), [t for t, _ in excluded])
    print(n, "not excluded", len(lp_feasible), lp_feasible)

if __name__ == "__main__":
    main()
