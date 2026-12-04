"""Case p=5 of Lemma lemma_n64: for each projective 4-divisible set R of 21 points (LinCode data
*21_k_4.2, k=6..9) and each plane pi that contains a line of R (pi inside V_R, or pi meeting V_R in
that line), the density rho of {phi : [phi|pi != 0] + w_R(phi)/4 even} exceeds 9/16.
Usage: python3 n64_p5_density.py DATA_DIR      (exact rational arithmetic)"""
import sys, itertools
import numpy as np
from fractions import Fraction
from lib.lincode import find, parse, columns, is_projective

def pc(f, x):
    y = f & x
    y ^= y >> 8; y ^= y >> 4; y ^= y >> 2; y ^= y >> 1
    return (y & 1).astype(np.int8)

sets = []
for k in (6, 7, 8, 9):
    sets += [(k, columns(c)) for c in parse(find(sys.argv[1], 21, k, 4)) if is_projective(c)]
print('projective sets:', len(sets))
worst = None; cases = 0
for m, cl in sets:
    S = set(cl)
    h = np.zeros(1 << m, dtype=np.int8)
    for f in range(1 << m):
        w = sum(bin(f & x).count('1') & 1 for x in cl); assert w % 4 == 0
        h[f] = (w // 4) & 1
    allf = np.arange(1 << m)
    for a, b in itertools.combinations(sorted(S), 2):
        c = a ^ b
        if c not in S or c < b: continue
        F = np.arange(1 << (m + 1)); lo = F & ((1 << m) - 1); e = (F >> m) & 1
        g = ((pc(lo, a) | pc(lo, b) | e).astype(np.int8)) ^ h[lo]
        r = Fraction(int((g == 0).sum()), 1 << (m + 1)); cases += 1
        worst = r if worst is None or r < worst else worst
        seen = set()
        for x in range(1, 1 << m):
            if x in (a, b, c): continue
            pl = frozenset([a, b, c, x, x ^ a, x ^ b, x ^ c])
            if pl in seen: continue
            seen.add(pl)
            g = ((pc(allf, a) | pc(allf, b) | pc(allf, x)).astype(np.int8)) ^ h
            r = Fraction(int((g == 0).sum()), 1 << m); cases += 1
            worst = r if r < worst else worst
print('cases:', cases, 'minimal rho:', worst, 'exceeds 9/16:', worst > Fraction(9, 16))
