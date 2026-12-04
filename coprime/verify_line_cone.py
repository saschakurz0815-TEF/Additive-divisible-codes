#!/usr/bin/env python3
"""Proposition prop_line_cone and the example after it for (q,h)=(3,4): rho'=1, L=8, c_X=8 for one point X of the line l, mu=1.
Builds the multiset K of n=97 lines of PG(5,3) (for each of 8 disjoint lines of the quotient PG(5,3)/l the 9 lines of a spread of the solid through l other than l,
pencils through X in the 8 remaining planes through l, one copy of l), and checks the coverage of every point (X: 25 times, every other point once),
so that the dual multiset of solids is 24-divisible with the weights 72^1 96^363 (Lemma lemma_dual_cover).  Usage: python3 verify_line_cone.py"""
import itertools
from collections import Counter
p, V = 3, 6
def add(a, b): return tuple((x + y) % p for x, y in zip(a, b))
def scale(c, a): return tuple((c * x) % p for x in a)
def norm(a):
    for x in a:
        if x: return scale(pow(x, -1, p), a)
def span(gens):
    pts = set()
    for co in itertools.product(range(p), repeat=len(gens)):
        v = (0,) * V
        for c, g in zip(co, gens): v = add(v, scale(c, g))
        if any(v): pts.add(norm(v))
    return frozenset(pts)
def e(i): return tuple(1 if j == i else 0 for j in range(V))
l = span([e(0), e(1)])
X = norm(e(0))
# quotient space coordinates 2..5 = F_9^2, F_9 = F_3[i]/(i^2+1), vector (x0 + x1 i, y0 + y1 i) -> (x0, x1, y0, y1)
def J4(w):   # multiplication by i on F_9^2: (x0,x1,y0,y1) -> (-x1,x0,-y1,y0)
    return ((-w[1]) % p, w[0], (-w[3]) % p, w[2])
def lift(w): return (0, 0) + tuple(w)
quot_points = sorted({norm(w) for w in itertools.product(range(p), repeat=4) if any(w)})
def f9_point(w):  # the F_9-multiples of w: points <w> and <Jw> ... the quotient line <w, J4(w)>
    return frozenset(norm(add(scale(a, w), scale(b, J4(w)))) for a in range(p) for b in range(p) if a or b)
quot_lines = sorted({f9_point(w) for w in quot_points}, key=lambda s: sorted(s))
assert len(quot_lines) == 10 and len(set().union(*quot_lines)) == 40
chosen = quot_lines[:8]
K = Counter()
covered = set()
for Q in chosen:
    w = sorted(Q)[0]
    a, b = lift(w), lift(J4(w))
    # spread of the solid <l, a, b> containing l: F_9-structure J with e0->e1, e1->-e0, a->b, b->-a (coefficients found by enumeration)
    solid = span([e(0), e(1), a, b])
    basis = [e(0), e(1), a, b]
    def J(v):
        for co in itertools.product(range(p), repeat=4):
            t = (0,) * V
            for c, g in zip(co, basis): t = add(t, scale(c, g))
            if t == v:
                c0, c1, c2, c3 = co
                img = [(-c1) % p, c0, (-c3) % p, c2]
                r = (0,) * V
                for c, g in zip(img, basis): r = add(r, scale(c, g))
                return r
    lines = {frozenset(span([v, J(v)])) for v in solid}
    lines = {L for L in lines if len(L) == 4}
    assert len(lines) == 10 and l in lines
    for L in lines:
        if L != l: K[L] += 1
    covered |= Q
# the 8 uncovered points of the quotient correspond to the planes l + <w>; pencils through X
for w in quot_points:
    if w in covered: continue
    for t in range(p):
        K[span([e(0), add(lift(w), scale(t, e(1)))])] += 1
K[l] += 1
n = sum(K.values())
cov = Counter()
for L, m in K.items():
    for pt in L: cov[pt] += m
allpts = sorted({norm(v) for v in itertools.product(range(p), repeat=V) if any(v)})
vals = Counter(cov[pt] for pt in allpts)
print("n =", n, "coverage values (value: number of points):", dict(vals), "X covered", cov[X], "times")
assert n == 97 and cov[X] == 25 and vals == {25: 1, 1: 363}
wts = Counter(n - cov[pt] for pt in allpts)
print("weights of the dual solids:", dict(wts), "all divisible by 24:", all(w % 24 == 0 for w in wts))
assert wts == {72: 1, 96: 363} and all(w % 24 == 0 for w in wts)
print("ALL OK")
