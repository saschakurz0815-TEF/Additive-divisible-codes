#!/usr/bin/env python3
"""Build the multiset of (h-1)-spaces of a chamber type given as a list of generator moves (names of tcalc.py)
on the standard chamber S_i=<e_0..e_{i-1}> and verify all hyperplane weights."""
import sys, re, itertools, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib8 import *
from tcalc import gs

def subspaces(F, n, k):
    """all k-dim subspaces of F_q^n (RREF matrices)"""
    q = F.q; out = []
    for piv in itertools.combinations(range(n), k):
        free = [(i, j) for i in range(k) for j in range(n) if j > piv[i] and j not in piv]
        for vals in itertools.product(range(q), repeat=len(free)):
            M = np.zeros((k, n), dtype=np.uint8)
            for i, p in enumerate(piv): M[i, p] = 1
            for (i, j), x in zip(free, vals): M[i, j] = x
            out.append(M)
    return out

def cone(a, X, v):
    """S_a + X"""
    return np.vstack([np.array([unit(v, i) for i in range(a)]).reshape(a, v), X])

def spread(F, a, i, h, v):
    """(h-a)-spread of coordinates a..i-1 (telescoped lifted MRD), coned over S_a"""
    d = h - a; out = [cone(a, embed(np.eye(d, dtype=np.uint8), list(range(a, a + d)), v), v)]
    top = a + d
    while top + d <= i:
        for X in mrd(F, list(range(top, top + d)), list(range(a, top)), v): out.append(cone(a, X, v))
        top += d
    assert top == i
    return out

def move_d(F, q, h, v, k, u, m0, M):
    N = k*gs(q, u)
    if h >= 4 and (q + 1)*(-(-N//(q*q*gs(q, h - 2)))) <= m0 and q*(-(-N//q**(h-1))) > m0:
        return move_d_quad(F, q, h, v, k, u, m0, M)
    return move_d_par(F, q, h, v, k, u, m0, M)

def move_d_quad(F, q, h, v, k, u, m0, M):
    """quadrangle units (proof of thm_plus_q2_general), k units per point of U=<e_{h+1}..e_{h+u}>"""
    from fam import line_cover, solve
    nb = h + 1; Bc = list(range(nb)); Uc = list(range(nb, nb + u))
    Om = primitive_companion(F, 2); cover = line_cover(F, h - 2); p = unit(nb, 0); planes = []
    for L in cover:
        z1 = np.concatenate([[0, 0, 0], L[0]]).astype(np.uint8); z2 = np.concatenate([[0, 0, 0], L[1]]).astype(np.uint8)
        for a in F.allvec(2):
            wa = F.matmul(a[None, :], Om)[0]
            y1 = F.add[np.concatenate([[0], a, np.zeros(h - 2, dtype=np.uint8)]).astype(np.uint8), z1]
            y2 = F.add[np.concatenate([[0], wa, np.zeros(h - 2, dtype=np.uint8)]).astype(np.uint8), z2]
            planes.append(np.vstack([p, y1, y2]))
    N = k*gs(q, u); upts = F.points(u)
    tcnt = np.zeros(gs(q, nb), dtype=np.int64); pidx = F.index(p[None, :])[0]
    for s in range(N):
        Phi = planes[s % len(planes)]
        ip = F.index(F.span_points_rref(F.rref(Phi)[0][None]))[0]
        tcnt[ip] += 1; tcnt[pidx] -= 1
        uu = np.zeros(v, dtype=np.uint8); uu[Uc] = upts[s % len(upts)]
        for sv in F.allvec(2):
            d = np.concatenate([[1], sv]).astype(np.uint8); ws = F.matmul(sv[None, :], Om)[0]
            Lf = F.matmul(F.nullspace(d[None, :]), Phi); K = F.nullspace(Lf)
            b = solve(F, Phi, np.concatenate([[0], ws]).astype(np.uint8))
            bv = uu.copy(); bv[Bc] = b
            M.add(np.vstack([embed(K, Bc, v), bv[None, :]]), 1)
    assert tcnt.max() <= m0, (tcnt.max(), m0)
    Y = F.points(nb)
    for y, t in zip(Y, tcnt[F.index(Y)]):
        M.add(embed(F.nullspace(y[None, :]), Bc, v), m0 - t)

def move_d_par(F, q, h, v, k, u, m0, M):
    """k parallel classes per point of U=<e_{h+1}..e_{h+u}>, compensation by hyperplanes of B=S_{h+1}"""
    nb = h + 1; Bc = list(range(nb)); Uc = list(range(nb, nb + u))
    if h >= 3:
        Ls = mrd(F, [0, 1], list(range(2, nb)), nb)               # q^{h-1} disjoint lines of B^*
        cand = [F.rref(L)[0] for L in Ls]
    else:
        cand = [F.rref(np.vstack([F.nullspace(p[None, :])]))[0] for p in F.points(nb)]  # dual lines of points
    N = k*gs(q, u)
    if h == 2 and N <= q + 1:      # points of a conic of B=PG(2,q): no three collinear, t(H) <= 2
        con = [np.array([1, t, F.mul[t, t]], dtype=np.uint8) for t in range(q)] + [np.array([0, 0, 1], dtype=np.uint8)]
        cand = [F.rref(F.nullspace(p[None, :]))[0] for p in con]
    candpts = [F.index(F.span_points_rref(L[None]))[0] for L in cand]
    tcnt = np.zeros(gs(q, nb), dtype=np.int64); chosen = []
    for _ in range(N):                                             # greedy: minimise max t
        best = min(range(len(cand)), key=lambda j: (tcnt[candpts[j]].max(), tcnt[candpts[j]].sum()))
        chosen.append(best); tcnt[candpts[best]] += 1
    assert q*tcnt.max() <= m0, (q*tcnt.max(), m0)
    upts = F.points(u)
    for s, j in enumerate(chosen):
        uu = upts[s % len(upts)]
        K = F.nullspace(cand[j]); Kv = embed(K, Bc, v)               # (h-1)-dim, K <= H iff H^perp in L
        Wk = []; cur = Kv.copy()
        for jj in Bc:
            cnd = np.vstack([cur, unit(v, jj)])
            if F.rank(cnd) > F.rank(cur): Wk.append(unit(v, jj)); cur = cnd
        uvec = embed(uu, Uc, v)[0]
        for al, be in itertools.product(range(q), repeat=2):
            w = F.add[F.mul[al, Wk[0]], F.mul[be, Wk[1]]]
            M.add(np.vstack([Kv, F.add[uvec, w][None, :]]), 1)
    Y = F.points(nb)
    for y, t in zip(Y, tcnt[F.index(Y)]):
        M.add(embed(F.nullspace(y[None, :]), Bc, v), m0 - q*t)

def build(q, h, v, used):
    F = GF(q); M = MS(F, v)
    for name, x in used:
        if name == 'S_h': M.add(np.eye(v, dtype=np.uint8)[:h], x); continue
        m = re.match(r'I\((\d+),(\d+)\)', name)
        if m:
            a, b = map(int, m.groups())
            for Y in subspaces(F, b - a, h - a): M.add(cone(a, embed(Y, list(range(a, b)), v), v), x)
            continue
        m = re.match(r'MRD\((\d+);(\d+)-(\d+)\)', name)
        if m:
            a, i, mm = map(int, m.groups())
            for X in mrd(F, list(range(mm, i)), list(range(a, mm)), v): M.add(cone(a, X, v), x)
            continue
        m = re.match(r'Spr\((\d+);(\d+)\)', name)
        if m:
            a, i = map(int, m.groups())
            for X in spread(F, a, i, h, v): M.add(X, x)
            continue
        m = re.match(r'd\(k=(\d+),u=(\d+),m0=(\d+)\)', name)
        if m:
            k, u, m0 = map(int, m.groups())
            for _ in range(x): move_d(F, q, h, v, k, u, m0, M)
            continue
        raise ValueError(name)
    return F, M

def chamber_type(F, v, T):
    q = F.q; pm = np.zeros(gs(q, v), dtype=np.int64)
    for i, c in T.items():
        P = F.points(i); P = np.hstack([P, np.zeros((len(P), v - i), dtype=np.uint8)])
        pm[F.index(P)] += c
    return pm

def check(q, h, v, Delta, used, T=None, expect=None, label=''):
    F, M = build(q, h, v, used)
    n, W = weights(F, M); rk = total_rank(F, M)
    ok = all(w % Delta == 0 for w in W) and (expect is None or n == expect)
    s = f"{label} q={q} h={h} v={v} n={n} rank={rk} {Delta}-div={ok} W={dict(sorted(W.items()))}"
    if T is not None:
        s += f" type-ok={np.array_equal(point_multiset(F, M), chamber_type(F, v, T))}"
    print(s, flush=True); return ok
