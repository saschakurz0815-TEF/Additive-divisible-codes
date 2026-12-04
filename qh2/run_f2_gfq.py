"""Proposition prop_qh2_f2 for h=3 and arbitrary prime power q (arithmetic of GF(q) by tables), e.g. q=4 (the length 9359 of Table table_N_sets).
Same construction as run_f2.py (h=3): the multiset of 3-dimensional subspaces of F_q^8 (the (h-1)-spaces, h=3) is built,
its point multiset is compared with the type b[8]+a q[7]+(q-b)q^3[5]+(q-1-a)q^4[4]+2q^3[3] (dimensions of the solids), all hyperplane weights
are computed and tested for divisibility by q^{h+2}=q^5.
Usage: python3 run_f2_gfq.py q [h=3]   (q=2,3 reproduce logs/f2_q_3.log, q=4 takes about 5 minutes)"""
import sys, itertools
import numpy as np
from collections import Counter

# ---------------- GF(q) by tables ----------------
class Field:
    def __init__(s, q):
        p = next(d for d in range(2, q + 1) if q % d == 0); e = 0; t = q
        while t > 1: assert t % p == 0; t //= p; e += 1
        s.q, s.p, s.e = q, p, e
        digs = lambda x: [(x // p**i) % p for i in range(e)]
        enc = lambda d: sum(c * p**i for i, c in enumerate(d))
        s.ADD = np.array([[enc([(a + b) % p for a, b in zip(digs(x), digs(y))]) for y in range(q)] for x in range(q)], dtype=np.int64)
        s.NEG = np.array([enc([(-a) % p for a in digs(x)]) for x in range(q)], dtype=np.int64)
        if e == 1: f = [0, 1]
        else:                       # monic irreducible polynomial of degree e over F_p (no root / factor of smaller degree)
            def pm(a, b):           # multiplication of coefficient lists mod p
                r = [0] * (len(a) + len(b) - 1)
                for i, x in enumerate(a):
                    for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % p
                return r
            def divides(g, f):
                f = f[:]
                while len(f) >= len(g):
                    c = f[-1] * pow(g[-1], p - 2, p) % p
                    for i in range(len(g)): f[len(f) - len(g) + i] = (f[len(f) - len(g) + i] - c * g[i]) % p
                    f.pop()
                return not any(f)
            f = None
            for c in itertools.product(range(p), repeat=e):
                cand = list(c) + [1]
                if not any(divides(list(g) + [1], cand) for d in range(1, e // 2 + 1) for g in itertools.product(range(p), repeat=d)):
                    f = cand; break
        def mulel(x, y):
            a, b = digs(x), digs(y); r = [0] * (2 * e - 1)
            for i, u in enumerate(a):
                for j, w in enumerate(b): r[i + j] = (r[i + j] + u * w) % p
            for k in range(len(r) - 1, e - 1, -1):
                c = r[k]
                if c:
                    for i in range(e + 1): r[k - e + i] = (r[k - e + i] - c * f[i]) % p
            return enc(r[:e])
        s.MUL = np.array([[mulel(x, y) for y in range(q)] for x in range(q)], dtype=np.int64)
        s.INV = np.zeros(q, dtype=np.int64)
        for x in range(1, q): s.INV[x] = next(y for y in range(1, q) if s.MUL[x, y] == 1)
    def add(s, A, B): return s.ADD[A, B]
    def sub(s, A, B): return s.ADD[A, s.NEG[B]]
    def smul(s, c, A): return s.MUL[c, A]
    def msum(s, X, axis):           # sum along an axis
        X = np.moveaxis(X, axis, 0); r = X[0]
        for t in X[1:]: r = s.ADD[r, t]
        return r
    def matmul(s, A, B):            # A (r x k) @ B (k x c) or vector
        A = np.asarray(A, dtype=np.int64); B = np.asarray(B, dtype=np.int64)
        return s.msum(s.MUL[A[..., :, :, None], B[None, :, :]] if B.ndim == 2 else s.MUL[A, B[None, :]], -2 if B.ndim == 2 else -1)
    def mv(s, M, x): return s.msum(s.MUL[np.asarray(M), np.asarray(x)[None, :]], 1)

F = None
def e_(v, i): x = np.zeros(v, dtype=np.int64); x[i] = 1; return x
def S(v, k): return [e_(v, i) for i in range(k)]
def pad(x, v): y = np.zeros(v, dtype=np.int64); y[:len(x)] = x; return y

def rref(B):
    A = np.array(B, dtype=np.int64).copy(); rows, cols = A.shape; r = 0; piv = []
    for c in range(cols):
        pr = next((i for i in range(r, rows) if A[i, c]), None)
        if pr is None: continue
        A[[r, pr]] = A[[pr, r]]
        A[r] = F.smul(F.INV[A[r, c]], A[r])
        for i in range(rows):
            if i != r and A[i, c]: A[i] = F.sub(A[i], F.smul(A[i, c], A[r]))
        piv.append(c); r += 1
        if r == rows: break
    return A, piv
def rank(B): return len(rref(B)[1])
def nullspace(B, v):
    A, piv = rref(B); N = []
    for f in [c for c in range(v) if c not in piv]:
        x = np.zeros(v, dtype=np.int64); x[f] = 1
        for i, c in enumerate(piv): x[c] = F.NEG[A[i, f]]
        N.append(x)
    return N
def complement(sub, amb):
    cur = [np.array(x) for x in sub]; out = []
    for x in amb:
        if rank(cur + [x]) > len(cur): cur.append(np.array(x)); out.append(np.array(x))
    return out

class Space:
    def __init__(s, v):
        q = F.q; s.v = v
        allv = np.array(list(itertools.product(range(q), repeat=v)), dtype=np.int64)
        first = (allv != 0).argmax(axis=1); nz = (allv != 0).any(axis=1)
        lead = allv[np.arange(len(allv)), first]
        s.P = allv[nz & (lead == 1)]
        s.w = q ** np.arange(v)[::-1]
        s.idx = -np.ones(q ** v, dtype=np.int64); s.idx[s.P @ s.w] = np.arange(len(s.P))
    def norm(s, X):
        out = np.empty_like(X)
        for r in range(len(X)):
            nzc = np.nonzero(X[r])[0]; out[r] = F.smul(F.INV[X[r][nzc[0]]], X[r])
        return out
    def coeffs(s, k): return np.array([c for c in itertools.product(range(F.q), repeat=k) if any(c) and c[np.nonzero(c)[0][0]] == 1], dtype=np.int64)
    def points_of(s, B):
        B = np.array(B, dtype=np.int64); C = s.coeffs(len(B))
        return s.idx[s.norm(F.matmul(C, B)) @ s.w]
    def chi(s, B):
        m = np.zeros(len(s.P), dtype=np.int64); m[s.points_of(B)] += 1; return m

def all_subspaces_dim(amb, k):
    d = len(amb); A = np.array(amb); res = []
    for piv in itertools.combinations(range(d), k):
        free = [(r, c) for r in range(k) for c in range(d) if c > piv[r] and c not in piv]
        for vals in itertools.product(range(F.q), repeat=len(free)):
            M = np.zeros((k, d), dtype=np.int64)
            for r in range(k): M[r, piv[r]] = 1
            for (r, c), x in zip(free, vals): M[r, c] = x
            res.append(F.matmul(M, A))
    return res

def mult_matrices(m):
    """all multiplication matrices of GF(q^m) = F_q[x]/(f) over F_q in the basis 1,x,..,x^{m-1}"""
    if m == 1: return [np.array([[a]]) for a in range(F.q)]
    def divides(g, f):
        f = list(f)
        while len(f) >= len(g):
            c = F.MUL[f[-1], F.INV[g[-1]]]
            for i in range(len(g)): f[len(f) - len(g) + i] = F.sub(f[len(f) - len(g) + i], F.MUL[c, g[i]])
            f.pop()
        return not any(f)
    f = None
    for c in itertools.product(range(F.q), repeat=m):
        cand = list(c) + [1]
        if not any(divides(list(g) + [1], cand) for d in range(1, m // 2 + 1) for g in itertools.product(range(F.q), repeat=d)):
            f = cand; break
    C = np.zeros((m, m), dtype=np.int64)
    for i in range(1, m): C[i, i - 1] = 1
    for i in range(m): C[i, m - 1] = F.NEG[f[i]]
    pows = [np.eye(m, dtype=np.int64)]
    for i in range(1, m): pows.append(F.matmul(pows[-1], C))
    mats = []
    for c in itertools.product(range(F.q), repeat=m):
        M = np.zeros((m, m), dtype=np.int64)
        for ci, Pi in zip(c, pows): M = F.add(M, F.smul(ci, Pi))
        mats.append(M)
    return mats

def mrd(Sm, W, Sa=()):
    mp = len(Sm); hp = len(W); out = []
    for M in mult_matrices(mp):
        rows = []
        for k in range(hp):
            c = F.mv(M, e_(mp, k))
            r = np.array(W[k], dtype=np.int64)
            for l in range(mp): r = F.add(r, F.smul(int(c[l]), np.array(Sm[l])))
            rows.append(r)
        out.append(np.array(list(Sa) + rows))
    return out

def build_f2_h3(q, a, b, sp):
    h = 3; v = 2 * h + 2
    Bd, Ed, Fd = h + 1, h + 2, 2 * h + 1
    mem = []
    for X in mrd(S(v, Ed), [e_(v, i) for i in range(Ed, v)]): mem.append((X, b))
    if a > 0:
        for X in mrd(S(v, Bd), [e_(v, i) for i in range(Bd, Fd)]): mem.append((X, a * q))
    c1 = (q - 1 - a) * (q - 1) * q
    if c1 > 0:
        for X in all_subspaces_dim(S(v, Bd), h): mem.append((X, c1))
    dE = Ed; Ecoords = [e_(dE, i) for i in range(dE)]; pvec = e_(dE, h + 1)
    rho = [pvec, e_(dE, 0), e_(dE, 1)]
    lines_rho = [L[:, :dE] for L in all_subspaces_dim([pad(x, v) for x in rho], 2)]
    Lmult = []
    kappa = 2 * q * q + (q * q - 1) * (q - b); y = q * q + (q - 1) * (q - b); z = q + (q - 1) * (q - b)
    for X in mrd(rho, complement(rho, Ecoords)): Lmult.append((X, kappa))
    for L in lines_rho:
        through = rank(list(L) + [pvec]) == 2
        Lmult.append((L, y if through else z))
    for L, mu in Lmult:
        Xp = nullspace(L, dE)
        mem.append((np.array([pad(x, v) for x in Xp]), mu))
    return mem

def weights(sp, mem, h):
    Y = sp.P.T; cnt = np.zeros(len(sp.P), dtype=np.int64)
    for b, m in mem:
        assert len(b) == h and rank(b) == h
        z = np.all(F.msum(F.MUL[np.asarray(b)[:, :, None], Y[None, :, :]], 1) == 0, axis=0)
        cnt += m * z
    return cnt

def pointmult(sp, mem):
    m = np.zeros(len(sp.P), dtype=np.int64)
    for b, mu in mem: m[sp.points_of(b)] += mu
    return m

if __name__ == "__main__":
    q = int(sys.argv[1]); h = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    assert h == 3
    F = Field(q); v = 2 * h + 2; sp = Space(v)
    for a in range(q):
        for b in range(1, q):
            mem = build_f2_h3(q, a, b, sp)
            n = sum(m for _, m in mem)
            target = (b * sp.chi(S(v, v)) + a * q * sp.chi(S(v, 2 * h + 1)) + (q - b) * q**h * sp.chi(S(v, h + 2))
                      + (q - 1 - a) * q**(h + 1) * sp.chi(S(v, h + 1)) + 2 * q**3 * sp.chi(S(v, 2 * h - 1)))
            ok = np.array_equal(pointmult(sp, mem), target)
            w = n - weights(sp, mem, h)
            dist = Counter(w.tolist())
            div = all(x % q**(h + 2) == 0 for x in dist)
            pred = 2 * q**(h + 3) + q**(h + 2) + 2 * q**3 + a * q + b
            print(q, h, a, b, "n", n, n == pred, "type", ok, "div", div, sorted((k // q**(h + 2), c) for k, c in dist.items()), flush=True)
