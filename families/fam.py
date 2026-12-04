#!/usr/bin/env python3
"""Builders of the Section 4 families with lib8. Coordinates in V=F_q^{2h+1}:
A=<e_0..e_{h-2}>, B=<e_0..e_h>, U=<e_{h+1}..e_{2h-2}>, D=B+U, W=<e_{h+1}..e_{2h}>."""
import sys, itertools, time, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib8 import *

def thm_C(q, h, c):
    F = GF(q); v = 2*h + 1; M = MS(F, v)
    A = np.array([unit(v, i) for i in range(h - 1)])
    comp = list(range(h - 1, v))
    for p in F.points(len(comp)): M.add(np.vstack([A, embed(p, comp, v)]), c)
    yc = q**(h+1) - c*q*gauss(q, h)
    for H in hyperplanes_of(F, list(range(h + 1)), v):
        M.add(H, yc if F.rank(np.vstack([H, A])) == h else c)
    return F, M, v

def ring_family(q, h, c, d):
    F = GF(q); v = 2*h + 1; M = MS(F, v)
    assert (c + d*q**h) % gauss(q, h) == 0
    e = (c + d*q**h)//gauss(q, h)
    for X in mrd(F, list(range(h + 1, v)), list(range(h + 1)), v): M.add(X, c)
    for H in hyperplanes_of(F, list(range(h + 1)), v): M.add(H, e)
    return F, M, v

def solve(F, A, rhs):
    r, n = A.shape
    Mx = np.hstack([A, np.asarray(rhs, dtype=np.uint8)[:, None]])
    R, piv = F.rref(Mx); assert n not in piv
    x = np.zeros(n, dtype=np.uint8)
    for i, pc in enumerate(piv): x[pc] = R[i, n]
    assert np.array_equal(F.matmul(A, x[:, None])[:, 0], np.asarray(rhs, dtype=np.uint8))
    return x

def plus_q2(q, h, c):
    """Theorem thm_plus_q2 for h=3: the units of case (P) of Lemma lemma_moves_general(g) (parallel classes P(u,K), K among duals of lifted MRD lines)"""
    F = GF(q); v = 2*h + 1; nb = h + 1; M = MS(F, v)
    Bc = list(range(nb)); Uc = list(range(h + 1, 2*h - 1))
    for X in mrd(F, list(range(h + 1, v)), Bc, v): M.add(X, c)
    Ls = mrd(F, [0, 1], list(range(2, nb)), nb)
    Ks = [F.nullspace(L) for L in Ls]
    upts = F.points(len(Uc)); pairs = []; i = 0
    for u in upts:
        for s in range(q*q): pairs.append((u, i % len(Ks))); i += 1
    tcnt = np.zeros(gauss(q, nb), dtype=np.int64)
    Lpts = F.index(F.span_points_rref(np.array([F.rref(L)[0] for L in Ls])))   # dual points on L_a
    for u, a in pairs:
        tcnt[Lpts[a]] += 1
        K = Ks[a]; Kv = embed(K, Bc, v)
        Wk = []; cur = Kv.copy()
        for j in Bc:
            cand = np.vstack([cur, unit(v, j)])
            if F.rank(cand) > F.rank(cur): Wk.append(unit(v, j)); cur = cand
        uvec = embed(u, Uc, v)[0]
        for al, be in itertools.product(range(q), repeat=2):
            w = F.add[F.mul[al, Wk[0]], F.mul[be, Wk[1]]]
            M.add(np.vstack([Kv, F.add[uvec, w][None, :]]), 1)
    m0 = (q - 1)*(q - c) + q
    Y = F.points(nb); ti = F.index(Y)
    for y, t in zip(Y, tcnt[ti]):
        mH = m0 - q*t
        if mH < 0: return None
        M.add(embed(F.nullspace(y[None, :]), Bc, v), mH)
    return F, M, v

def line_cover(F, m):
    q = F.q; lines = []; k = m
    while k >= 4:
        for X in mrd(F, [k - 2, k - 1], list(range(k - 2)), m): lines += [X]*(q + 1)
        k -= 2
    if k == 2: lines += [np.array([unit(m, 0), unit(m, 1)])]*(q + 1)
    else: lines += hyperplanes_of(F, [0, 1, 2], m)
    return lines

def plus_q2_general(q, h, c):
    """Theorem thm_plus_q2 for h>=4: the units of case (Q) of Lemma lemma_moves_general(g) (quadrangle units)"""
    F = GF(q); v = 2*h + 1; nb = h + 1; M = MS(F, v)
    Bc = list(range(nb)); Uc = list(range(h + 1, 2*h - 1))
    for X in mrd(F, list(range(h + 1, v)), Bc, v): M.add(X, c)
    Om = primitive_companion(F, 2)       # multiplication by omega in F_{q^2}=F_q^2
    cover = line_cover(F, h - 2)
    # check cover: every point of Z on q+1 lines
    cc = np.bincount(F.index(F.span_points_rref(np.array([F.rref(L)[0] for L in cover]))).ravel(), minlength=gauss(q, h - 2))
    assert set(cc.tolist()) == {q + 1} and len(cover) == gauss(q, h - 2)
    p = unit(nb, 0); planes = []
    for L in cover:
        z1 = np.concatenate([[0, 0, 0], L[0]]).astype(np.uint8); z2 = np.concatenate([[0, 0, 0], L[1]]).astype(np.uint8)
        for a in F.allvec(2):
            wa = F.matmul(a[None, :], Om)[0]
            y1 = F.add[np.concatenate([[0], a, np.zeros(h - 2, dtype=np.uint8)]).astype(np.uint8), z1]
            y2 = F.add[np.concatenate([[0], wa, np.zeros(h - 2, dtype=np.uint8)]).astype(np.uint8), z2]
            planes.append(np.vstack([p, y1, y2]))
    upts = F.points(len(Uc)); assert len(planes) == q*q*len(upts)
    tcnt = np.zeros(gauss(q, nb), dtype=np.int64)
    pidx = F.index(p[None, :])[0]
    for i, Phi in enumerate(planes):
        assert F.rank(Phi) == 3
        ip = F.index(F.span_points_rref(F.rref(Phi)[0][None]))[0]
        tcnt[ip] += 1; tcnt[pidx] -= 1
        u = np.zeros(v, dtype=np.uint8); u[Uc] = upts[i//(q*q)]
        cov = 0
        for s in F.allvec(2):
            d = np.concatenate([[1], s]).astype(np.uint8)
            ws = F.matmul(s[None, :], Om)[0]
            Lf = F.matmul(F.nullspace(d[None, :]), Phi)       # 2 functionals
            K = F.nullspace(Lf)                                # L^perp in B, dim h-1
            b = solve(F, Phi, np.concatenate([[0], ws]).astype(np.uint8))
            bv = u.copy(); bv[Bc] = b
            X = np.vstack([embed(K, Bc, v), bv[None, :]]); assert F.rank(X) == h
            M.add(X, 1)
    m0 = (q - 1)*(q - c) + q
    Y = F.points(nb)
    for y, t in zip(Y, tcnt[F.index(Y)]):
        assert m0 - t >= 0
        M.add(embed(F.nullspace(y[None, :]), Bc, v), m0 - t)
    return F, M, v

def verify(name, res, Delta, expect, T=None, do_points=False):
    t0 = time.time()
    if res is None:
        print(f"{name}: construction not applicable (negative multiplicity)", flush=True); return None
    F, M, v = res
    n, W = weights(F, M)
    ok = all(w % Delta == 0 for w in W) and n == expect
    rk = total_rank(F, M)
    s = f"{name}: n={n} (exp {expect}) distinct={len(M.d)} rank={rk}/{v} {Delta}-div={ok} W={dict(sorted(W.items()))}"
    if do_points and T is not None:
        pm = point_multiset(F, M)
        s += f" pointmultiset==T:{np.array_equal(pm, T(F, v))}"
    print(s + f" [{time.time()-t0:.1f}s]", flush=True)
    return ok and rk == v
