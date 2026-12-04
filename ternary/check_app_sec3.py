"""Checks the generator matrices of Appendix app_sec3 against the LinCode files.
Usage: python3 check_app_sec3.py DATA_DIR
Each matrix generates a 3-divisible code of the stated length and dimension that is equivalent to a code of the file
n_k_3.3 (equal invariants), and the multiset of points of the n=9 matrix has three points of multiplicity 2 and three
points of multiplicity 1.  The projective two-weight codes [10,4,{6,9}] and [11,5,{6,9}] are looked for in the files.
"""
import sys, collections
import numpy as np
from lincode3 import *

MATS = {
 (9, 3): ['111110100', '011221010', '122220001'],
 (10, 3): ['1111100100', '0022211010', '0211201001'],
 (10, 4): ['1111101000', '0112210100', '1222200010', '0221110001']}

def points(G):
    out = collections.Counter()
    for col in G.T:
        v = tuple(int(x) for x in col)
        f = next(x for x in v if x)
        out[tuple((x * f) % 3 for x in v)] += 1
    return out

def main(data):
    files = find_files(data); ok = True
    for (n, k), rows in MATS.items():
        G = np.array([[int(x) for x in r] for r in rows], dtype=np.int64)
        i = invariant(G)
        div3 = G.shape == (k, n) and (weights(G) % 3 == 0).all()
        infile = [c for c in parse(files[(n, k, 3)]) if invariant(c['G']) == i]
        good = div3 and i is not None and len(infile) == 1
        ok &= good
        print('[%d,%d]_3 matrix: weights %s, equivalent to %d code(s) of %d_%d_3.3 %s' % (
            n, k, sorted(set(weights(G).tolist())), len(infile), n, k, 'ok' if good else 'FAIL'))
    G = np.array([[int(x) for x in r] for r in MATS[(9, 3)]], dtype=np.int64)
    prof = sorted(collections.Counter(points(G).values()).items())
    good = prof == [(1, 3), (2, 3)]; ok &= good
    print('n=9: multiplicity profile (multiplicity, number of points):', prof, 'ok' if good else 'FAIL')
    for n, k in ((10, 4), (11, 5)):
        two = []
        for c in parse(files[(n, k, 3)]):
            w = set(weights(c['G']).tolist()); p = points(c['G'])
            if w == {6, 9} and max(p.values()) == 1:
                two.append(c)
        good = len(two) == 1; ok &= good
        print('[%d,%d]_3: projective codes with weights {6,9} in %d_%d_3.3: %d %s' % (n, k, n, k, len(two), 'ok' if good else 'FAIL'))
    print('ALL OK' if ok else 'FAILURES')

if __name__ == '__main__':
    main(sys.argv[1])
