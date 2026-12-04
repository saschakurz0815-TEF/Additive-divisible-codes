#!/usr/bin/env python3
"""Table table_few_weight, last column: d_G(n) is the largest d with ceil(g_q(r, d q^(h-1)) / [h]_q) <= n, where g_q(k, D) = sum_{i<k} ceil(D / q^i)
(Griesmer type bound for additive [n, r/h, d]_q^h codes, Kurz, arXiv:2412.14615, Lemma 15).  Usage: python3 check_dG.py"""
def g(q, k, D): return sum(-(-D // q**i) for i in range(k))
def bound(q, h, r, d): return -(-g(q, r, d * q**(h - 1)) // ((q**h - 1)//(q - 1)))
def dG(q, h, r, n):
    d = 0
    while bound(q, h, r, d + 1) <= n: d += 1
    return d
ROWS = [(2,2,25,5,19),(2,2,29,5,22),(2,2,30,5,23),(2,2,81,6,61),(2,2,83,6,63),(2,3,49,7,43),(2,3,53,7,46)]
ROWS += [(2,3,120+c,7,105+c) for c in range(1,7)]
ROWS += [(2,3,107,8,93),(2,3,161,8,141),(2,3,163,8,143)]
ROWS += [(3,2,108+c,5,96+c) for c in (1,2)] + [(3,2,117+c,5,104+c) for c in (1,2,3)]
ROWS += [(4,2,320+c,5,300+c) for c in (1,2,3)] + [(4,2,336+c,5,315+c) for c in (1,2,3,4)]
ROWS += [(4,2,161,5,150),(4,2,169,5,158),(2,4,97,9,91),(2,4,101,9,94)]
bad = 0
for q, h, n, r, tab in ROWS:
    val = dG(q, h, r, n)
    print(f"(q,h)=({q},{h}) n={n} r={r}: d_G={val} table={tab} {'ok' if val == tab else 'MISMATCH'}")
    bad += val != tab
print("ALL OK" if not bad else f"{bad} MISMATCHES")
