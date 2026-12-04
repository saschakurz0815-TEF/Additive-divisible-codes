#!/usr/bin/env python3
"""Corollary cor_qh3(a) for j=2 (the paragraph after the corollary): for rho=b+aq the multiset of (h-1)-spaces of V=F_q^{2h+2} consisting of
b copies of each (h-1)-space through A, a(q-1) copies of each such space in S_{2h+1}, a lifted MRD partitions of S_{2h+1} minus B,
(q-b)q^h copies of each of the q^2 spaces X with A<X<S_{h+2}, X not in B, y_AB copies of each space between A and B, and b copies of each hyperplane of B,
where y_AB = q^h(q^2-rho) + a - [h]_q b.  The script checks the length (2q+1)q^{h+2}+rho, the divisibility by q^{h+2} and prints the weight enumerator
(compare Table table_few_weight).  Usage: python3 check_cor_qh3a.py"""
import numpy as np
from check_table_few_weight import enum
from fam import *

def cor_qh3a(q, h, a, b):
    F = GF(q); v = 2*h + 2; M = MS(F, v)
    rho = b + a*q
    A = np.array([unit(v, i) for i in range(h - 1)])
    Bbasis = np.array([unit(v, i) for i in range(h + 1)])
    for coords, mult in ((list(range(h - 1, v)), b), (list(range(h - 1, 2*h + 1)), a*(q - 1))):
        if mult:
            for p in F.points(len(coords)): M.add(np.vstack([A, embed(p, coords, v)]), mult)
    for _ in range(a):
        for X in mrd(F, list(range(h + 1, 2*h + 1)), list(range(h + 1)), v): M.add(X, 1)
    yAB = q**h * (q*q - rho) + a - gauss(q, h) * b
    assert yAB >= 0
    for p in F.points(3):
        X = np.vstack([A, embed(p, [h - 1, h, h + 1], v)])
        inB = F.rank(np.vstack([X, Bbasis])) == h + 1
        M.add(X, yAB if inB else (q - b) * q**h)
    for H in hyperplanes_of(F, list(range(h + 1)), v): M.add(H, b)
    return F, M, v

if __name__ == "__main__":
    for q, h, a, b in ((2, 2, 0, 1), (2, 2, 1, 1), (2, 3, 0, 1), (2, 3, 1, 1), (3, 2, 0, 1), (3, 2, 1, 2)):
        F, M, v = cor_qh3a(q, h, a, b)
        n, W, spanning = enum(F, M, v, q)
        rho = b + a*q
        assert n == (2*q + 1)*q**(h + 2) + rho, n
        assert all(w % q**(h + 2) == 0 for w in W)
        print(f"(q,h)=({q},{h}) a={a} b={b} rho={rho}: n={n} d={min(W)} enumerator={W} spanning={spanning}")
    print("ALL OK")
