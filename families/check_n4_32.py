#!/usr/bin/env python3
"""Subsection sub_qh23, the elements 161 and 169 of N_4^{32,2}: builds the two multisets of lines in PG(4,4) described in the text
(a) the 85 lines through P, 12 copies of each of the 5 lines of E through P, one copy of each of the other 16 lines of E,
(b) a lifted MRD partition of V minus E into 64 lines and 5 copies of each of the 21 lines of E,
checks the lengths, the point multisets chi_V+16 chi_E+128 chi_P and chi_V+24 chi_E, and the weights of all 341 hyperplanes (divisible by 32).
Usage: python3 check_n4_32.py"""
import itertools
from collections import Counter
from lib8 import GF

F = GF(4)
add, mul, neg, inv = F.add, F.mul, F.neg, F.inv
V = 5

def vec_add(a, b): return tuple(int(add[x, y]) for x, y in zip(a, b))
def vec_scale(c, a): return tuple(int(mul[c, x]) for x in a)
def normalize(a):
    for x in a:
        if x: return vec_scale(int(inv[x]), a)
    return a
def dot(a, b):
    s = 0
    for x, y in zip(a, b): s = int(add[s, mul[x, y]])
    return s
POINTS = sorted({normalize(v) for v in itertools.product(range(4), repeat=V) if any(v)})
assert len(POINTS) == 341

def span_points(gens):
    pts = set()
    for coeffs in itertools.product(range(4), repeat=len(gens)):
        v = (0,) * V
        for c, g in zip(coeffs, gens): v = vec_add(v, vec_scale(c, g))
        if any(v): pts.add(normalize(v))
    return frozenset(pts)

def e(i): return tuple(1 if j == i else 0 for j in range(V))
P = e(0)
E = span_points([e(0), e(1), e(2)])
lines_of_E = {span_points([a, b]) for a in E for b in E if a != b}
assert len(lines_of_E) == 21
lines_E_through_P = [L for L in lines_of_E if normalize(P) in L]
assert len(lines_E_through_P) == 5
other_E_lines = [L for L in lines_of_E if L not in lines_E_through_P]
Pn = normalize(P)
lines_through_P = {span_points([P, q]) for q in POINTS if q != Pn}
assert len(lines_through_P) == 85

multiset_a = Counter()
for L in lines_through_P: multiset_a[L] += 1
for L in lines_E_through_P: multiset_a[L] += 12
for L in other_E_lines: multiset_a[L] += 1

# field F_64 = F_4[x]/(x^3 + c2 x^2 + c1 x + c0), irreducible cubic found by search (no root in F_4)
def poly_eval(c, t):
    r = 0
    for k, ck in enumerate(c): r = int(add[r, mul[ck, F_pow(t, k)]])
    return r
def F_pow(t, k):
    r = 1
    for _ in range(k): r = int(mul[r, t])
    return r
for c in itertools.product(range(4), repeat=3):
    cub = list(c) + [1]
    if all(poly_eval(cub, t) != 0 for t in range(4)): CUB = cub; break
def f64_mul(a, b):
    r = [0] * 5
    for i in range(3):
        for j in range(3): r[i + j] = int(add[r[i + j], mul[a[i], b[j]]])
    for d in (4, 3):
        f = r[d]; r[d] = 0
        for k in range(3): r[d - 3 + k] = int(add[r[d - 3 + k], neg[mul[f, CUB[k]]]])
    return tuple(r[:3])
# lifted MRD: W = <e3, e4> inside the complement of S_3 = E; S_3 = <e0,e1,e2> identified with F_64; X_a = {w + a*iota(w)}
# coordinates: V = S_3 (coordinates 0..2) + W (coordinates 3,4); iota(w) = w_3 + w_4 * x
lines_mrd = []
for a in itertools.product(range(4), repeat=3):
    gens = []
    for w in ((1, 0), (0, 1)):
        iw = (w[0], w[1], 0)
        img = f64_mul(a, iw)
        gens.append(tuple(img) + w)
    lines_mrd.append(span_points(gens))
assert len(set(lines_mrd)) == 64 and all(not (L & E) for L in lines_mrd)
multiset_b = Counter(lines_mrd)
for L in lines_of_E: multiset_b[L] += 5

def check(ms, n, point_type, expected):
    assert sum(ms.values()) == n, sum(ms.values())
    pm = Counter()
    for L, m in ms.items():
        for p in L: pm[p] += m
    chi = lambda S, p: 1 if p in S else 0
    assert all(pm[p] == point_type(p) for p in POINTS)
    wts = Counter()
    for h in POINTS:
        inside = sum(m for L, m in ms.items() if all(dot(h, p) == 0 for p in L))
        wts[n - inside] += 1
    assert all(w % 32 == 0 for w in wts), wts
    codewords = {w: 3 * c for w, c in sorted(wts.items())}
    assert codewords == expected, codewords
    print(f"n={n} point multiset ok, 32-divisible, codewords by weight {codewords}")

check(multiset_a, 161, lambda p: 1 + 16 * (p in E) + 128 * (p == Pn), {64: 15, 128: 240, 160: 768})
check(multiset_b, 169, lambda p: 1 + 24 * (p in E), {64: 15, 160: 1008})
print("ALL OK")
