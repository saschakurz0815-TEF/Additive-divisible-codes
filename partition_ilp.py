"""Integer linear program for partitions of the point set of a projective 8-divisible [n,k]_2 code into
a planes, b lines, and c points (Subsection app_sec5_ilp).
Usage: python3 partition_ilp.py DATA_DIR n k1 k2 ... [a,b,c ...]
reads the LinCode files *n_k_8.2 in DATA_DIR; without explicit types the types of the table
are tested for which Lemma lemma_n<n> uses the program:
  n=45: 3^4 1^17, 3^2 2^10 1^1, 3^1 2^11 1^5, and the realizable 3^3 2^8, 3^2 2^9 1^4, 3^1 2^10 1^8, 2^15 (as test)
  n=46: 3^2 2^9 1^5      n=48: 3^1 2^12 1^5      n=49: 2^15 1^4      n=50: 2^11 1^17
For every projective code and type the program is feasible iff the partition exists.
"""
import sys, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from lib.lincode import find, parse, columns, is_projective

DEFAULT = {45: [(4,0,17),(2,10,1),(1,11,5),(3,8,0),(2,9,4),(1,10,8),(0,15,0)],
           46: [(2,9,5)], 48: [(1,12,5)], 49: [(0,15,4)], 50: [(0,11,17)]}

def structures(cols):
    S = set(cols); c = sorted(cols); lines = set(); planes = set()
    for a, b in itertools.combinations(c, 2):
        if a ^ b in S: lines.add(frozenset((a, b, a ^ b)))
    for a, b, d in itertools.combinations(c, 3):
        if d != a ^ b:
            pts = frozenset((a, b, d, a^b, a^d, b^d, a^b^d))
            if pts <= S: planes.add(pts)
    return c, sorted(map(sorted, lines)), sorted(map(sorted, planes))

def feasible(c, lines, planes, A, B, C):
    idx = {p: i for i, p in enumerate(c)}
    items = [('P', x) for x in planes] + [('L', x) for x in lines]
    N = len(items)
    if N == 0: return A == 0 and B == 0
    M = np.zeros((len(c), N))
    for j, (t, x) in enumerate(items):
        for p in x: M[idx[p], j] = 1
    cons = [LinearConstraint(M, -np.inf, 1)]
    for t, val in (('P', A), ('L', B)):
        row = np.array([1.0 if tt == t else 0.0 for tt, x in items]); cons.append(LinearConstraint(row, val, val))
    r = milp(np.zeros(N), constraints=cons, integrality=np.ones(N), bounds=Bounds(0, 1))
    return r.status == 0

if __name__ == '__main__':
    data, n = sys.argv[1], int(sys.argv[2])
    ks = [int(x) for x in sys.argv[3:] if ',' not in x]
    types = [tuple(map(int, x.split(','))) for x in sys.argv[3:] if ',' in x] or DEFAULT[n]
    for k in ks:
        for code in parse(find(data, n, k, 8)):
            if not is_projective(code): continue
            c, lines, planes = structures(columns(code))
            res = {'3^%d2^%d1^%d' % t: feasible(c, lines, planes, *t) for t in types}
            print('k=%d lines=%d planes=%d' % (k, len(lines), len(planes)), res, flush=True)
