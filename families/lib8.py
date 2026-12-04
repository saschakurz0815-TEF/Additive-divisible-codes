#!/usr/bin/env python3
"""Fast GF(q) toolkit (q in 2,3,4,5,7,8,9) for multisets of subspaces: exact hyperplane weights
via enumeration of the dual of every distinct member (RREF trick: no normalisation needed)."""
import numpy as np, itertools
from collections import Counter

PRIMES = {2:(2,1),3:(3,1),4:(2,2),5:(5,1),7:(7,1),8:(2,3),9:(3,2),11:(11,1),13:(13,1)}
IRR = {4:[1,1], 8:[1,1,0], 9:[1,0]}   # x^e = -(c0 + c1 x + ...)  : 4: x^2=x+1, 8: x^3=x+1, 9: x^2=-1

def gauss(q, i): return (q**i - 1)//(q - 1)

class GF:
    def __init__(self, q):
        p, e = PRIMES[q]; self.q, self.p, self.e = q, p, e
        def tovec(a): return [(a//p**i) % p for i in range(e)]
        def toint(v): return sum(int(x) * p**i for i, x in enumerate(v))
        add = np.zeros((q, q), dtype=np.int64); mul = np.zeros((q, q), dtype=np.int64)
        for a in range(q):
            for b in range(q):
                va, vb = tovec(a), tovec(b)
                add[a, b] = toint([(x + y) % p for x, y in zip(va, vb)])
                if e == 1: mul[a, b] = (a*b) % p
                else:
                    r = [0]*(2*e-1)
                    for i in range(e):
                        for j in range(e): r[i+j] = (r[i+j] + va[i]*vb[j]) % p
                    c = IRR[q]
                    for d in range(2*e-2, e-1, -1):
                        f = r[d]; r[d] = 0
                        for k in range(e): r[d-e+k] = (r[d-e+k] - f*c[k]) % p
                    mul[a, b] = toint(r[:e])
        self.add, self.mul = add.astype(np.uint8), mul.astype(np.uint8)
        self.neg = np.array([int(np.where(add[a] == 0)[0][0]) for a in range(q)], dtype=np.uint8)
        self.inv = np.array([0] + [int(np.where(mul[a] == 1)[0][0]) for a in range(1, q)], dtype=np.uint8)
        # sanity: field axioms (associativity of mul, distributivity)
        assert all(len(set(mul[a, 1:])) == q-1 for a in range(1, q))
        for a, b, c in itertools.product(range(q), repeat=3):
            assert mul[a, add[b, c]] == add[mul[a, b], mul[a, c]]
            assert mul[mul[a, b], c] == mul[a, mul[b, c]]
        self.pw = None

    def sub(self, a, b): return self.add[a, self.neg[b]]

    def matmul(self, A, B):
        A = np.asarray(A, dtype=np.uint8); B = np.asarray(B, dtype=np.uint8)
        R = np.zeros(A.shape[:-1] + B.shape[-1:], dtype=np.uint8)
        for k in range(A.shape[-1]):
            R = self.add[R, self.mul[A[..., k][..., None], B[..., k, :][..., None, :]]]
        return R

    def rref(self, M):
        M = np.array(M, dtype=np.uint8); r = 0; rows, cols = M.shape; piv = []
        for c in range(cols):
            nz = np.nonzero(M[r:, c])[0]
            if len(nz) == 0: continue
            pr = r + nz[0]
            if pr != r: M[[r, pr]] = M[[pr, r]]
            M[r] = self.mul[self.inv[M[r, c]], M[r]]
            for i in np.nonzero(M[:, c])[0]:
                if i != r:
                    M[i] = self.add[M[i], self.mul[self.neg[M[i, c]], M[r]]]
            piv.append(c); r += 1
            if r == rows: break
        return M[:r], piv

    def rank(self, M): return self.rref(M)[0].shape[0]

    def nullspace(self, M):
        M = np.atleast_2d(np.asarray(M, dtype=np.uint8)); n = M.shape[1]
        R, piv = self.rref(M)
        free = [c for c in range(n) if c not in piv]
        N = np.zeros((len(free), n), dtype=np.uint8)
        for t, f in enumerate(free):
            N[t, f] = 1
            for i, pc in enumerate(piv): N[t, pc] = self.neg[R[i, f]]
        return N

    def allvec(self, k):
        if k == 0: return np.zeros((1, 0), dtype=np.uint8)
        return np.array(list(itertools.product(range(self.q), repeat=k)), dtype=np.uint8)

    def points(self, k):
        """normalized points of F_q^k (first nonzero = 1), ordered consistent with index()"""
        out = []
        for l in range(k):
            rest = self.allvec(k - l - 1)
            P = np.zeros((len(rest), k), dtype=np.uint8); P[:, l] = 1; P[:, l+1:] = rest
            out.append(P)
        return np.vstack(out)

    def index(self, X):
        """X: (..., v) normalized vectors -> point index in 0..[v]-1 (bijective)"""
        q = self.q; v = X.shape[-1]
        pw = q ** np.arange(v - 1, -1, -1, dtype=np.int64)
        c = (X.astype(np.int64) * pw).sum(axis=-1)
        qp = q ** np.arange(0, v, dtype=np.int64)          # q^m
        m = np.searchsorted(qp, c, side='right') - 1        # q^m <= c < q^{m+1}
        return c - qp[m] + (qp[m] - 1)//(q - 1)

    def span_points_rref(self, R):
        """R: (batch, d, v) RREF bases -> (batch, [d], v) normalized points"""
        R = np.asarray(R, dtype=np.uint8); b, d, v = R.shape; q = self.q
        V = np.zeros((b, 1, v), dtype=np.uint8); parts = []
        for k in range(d - 1, -1, -1):
            parts.append(self.add[R[:, k, None, :], V])            # r_k + V_{k+1}
            if k > 0:
                lam = np.arange(q, dtype=np.uint8)
                S = self.mul[lam[:, None], R[:, k, None, :]]        # (b,q,v)
                V = self.add[V[:, None, :, :], S[:, :, None, :]].reshape(b, -1, v)
        return np.concatenate(parts[::-1], axis=1)

class MS:
    """multiset of subspaces stored by RREF key"""
    def __init__(self, F, v): self.F, self.v, self.d = F, v, {}
    def add(self, B, m=1):
        if m == 0: return
        assert m > 0, m
        R, _ = self.F.rref(B)
        k = R.tobytes() + bytes([R.shape[0]])
        if k in self.d: self.d[k][1] += m
        else: self.d[k] = [R, m]
    def card(self): return sum(m for _, m in self.d.values())

def hyperplane_counts(F, M, batch=None):
    """cnt[y] = number of members (with multiplicity) contained in hyperplane y^perp, for all [v] hyperplanes"""
    v = M.v; cnt = np.zeros(gauss(F.q, v), dtype=np.int64)
    bydim = {}
    for R, m in M.d.values(): bydim.setdefault(R.shape[0], []).append((R, m))
    for k, lst in bydim.items():
        d = v - k; npts = gauss(F.q, d)
        if batch is None: bs = max(1, int(3e7 // (npts * v)))
        else: bs = batch
        for s in range(0, len(lst), bs):
            chunk = lst[s:s+bs]
            Ps = np.array([F.rref(F.nullspace(R))[0] for R, _ in chunk], dtype=np.uint8)
            assert Ps.shape[1] == d
            pts = F.span_points_rref(Ps)                          # (b, npts, v)
            idx = F.index(pts).ravel()
            w = np.repeat(np.array([m for _, m in chunk], dtype=np.int64), npts)
            cnt += np.bincount(idx, weights=w, minlength=len(cnt)).astype(np.int64)
    return cnt

def point_multiset(F, M):
    v = M.v; cnt = np.zeros(gauss(F.q, v), dtype=np.int64)
    bydim = {}
    for R, m in M.d.values(): bydim.setdefault(R.shape[0], []).append((R, m))
    for k, lst in bydim.items():
        npts = gauss(F.q, k); bs = max(1, int(3e7 // (npts * v)))
        for s in range(0, len(lst), bs):
            chunk = lst[s:s+bs]
            pts = F.span_points_rref(np.array([R for R, _ in chunk], dtype=np.uint8))
            w = np.repeat(np.array([m for _, m in chunk], dtype=np.int64), npts)
            cnt += np.bincount(F.index(pts).ravel(), weights=w, minlength=len(cnt)).astype(np.int64)
    return cnt

def weights(F, M):
    n = M.card(); cnt = hyperplane_counts(F, M)
    return n, Counter((n - cnt).tolist())

def total_rank(F, M):
    rows = np.vstack([R for R, _ in M.d.values()])
    R = np.zeros((0, M.v), dtype=np.uint8)
    for s in range(0, len(rows), 200):
        R, _ = F.rref(np.vstack([R, rows[s:s+200]]))
        if R.shape[0] == M.v: break
    return R.shape[0]

# ---------- extension field and lifted MRD ----------
def primes_of(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: out.append(n)
    return out

def matpow(F, C, e):
    m = C.shape[0]; R = np.eye(m, dtype=np.uint8); B = C.copy()
    while e:
        if e & 1: R = F.matmul(R, B)
        B = F.matmul(B, B); e >>= 1
    return R

def primitive_companion(F, m, seed=1):
    """companion matrix C (row convention x -> xC) of a primitive polynomial of degree m"""
    q = F.q; N = q**m - 1; I = np.eye(m, dtype=np.uint8)
    if m == 1:
        for g in range(1, q):
            if all(matpow(F, np.array([[g]], dtype=np.uint8), N//r)[0, 0] != 1 for r in primes_of(N)):
                return np.array([[g]], dtype=np.uint8)
    rng = np.random.default_rng(seed)
    while True:
        tail = rng.integers(0, q, size=m).astype(np.uint8)
        if tail[0] == 0: continue
        C = np.zeros((m, m), dtype=np.uint8)
        for i in range(m - 1): C[i, i+1] = 1
        C[m-1] = F.neg[tail]
        if not np.array_equal(matpow(F, C, N), I): continue
        if all(not np.array_equal(matpow(F, C, N//r), I) for r in primes_of(N)): return C

def mrd(F, Wc, Sc, v):
    """Lemma moves (a): q^m h-spaces X_a = {w + a iota(w)} partitioning <Wc,Sc> \\ <Sc>"""
    h, m = len(Wc), len(Sc); assert m >= h
    C = primitive_companion(F, m)
    pws = [np.eye(m, dtype=np.uint8)]
    for j in range(1, h): pws.append(F.matmul(pws[-1], C))
    A = F.allvec(m)
    out = np.zeros((len(A), h, v), dtype=np.uint8)
    for j in range(h):
        out[:, j, Wc[j]] = 1
        out[:, j, Sc] = F.matmul(A, pws[j])
    return out

def unit(v, i, F=None):
    x = np.zeros(v, dtype=np.uint8); x[i] = 1; return x

def embed(B, coords, v):
    B = np.atleast_2d(np.asarray(B, dtype=np.uint8)); R = np.zeros((B.shape[0], v), dtype=np.uint8)
    R[:, coords] = B; return R

def hyperplanes_of(F, coords, v):
    k = len(coords)
    return [embed(F.nullspace(y[None, :]), coords, v) for y in F.points(k)]
