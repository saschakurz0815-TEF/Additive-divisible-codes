"""Canonical 9-divisible ternary codes: sums of a planes, b 3-fold lines and c 9-fold points of PG(k-1,3).
Usage: python3 canonical_codes.py DATA_DIR SAMPLES SEED n1 n2 ...
A plane contributes its 13 points with multiplicity 1 (3^2-divisible), a line its 4 points with multiplicity 3 and a
point multiplicity 9, so that a configuration has length n = 13a+12b+9c and is 9-divisible.  For every (a,b,c) with
this n, SAMPLES random relative positions of the components are drawn (components may intersect, contain or repeat
each other); the resulting codes are sorted into classes by the invariant of lincode3.py.  The output lists for
every dimension k the number of classes found, how many of them occur in the LinCode file n_k_9.3 in DATA_DIR, and the
number of codes in the table.  Since only finitely many positions are sampled, the numbers found are lower bounds.
"""
import sys, itertools, random, collections
import numpy as np
from lincode3 import *
from check_lincode3 import T9, load

def norm(v):
    for x in v:
        if x:
            return tuple((y * x) % 3 for y in v)      # x*x = 1 mod 3 for x in {1,2}

def randvec(pool, K):
    while True:
        v = np.zeros(K, dtype=np.int64)
        for b in pool:
            v = (v + random.randrange(3) * np.array(b)) % 3
        if v.any():
            return tuple(int(x) for x in v)

def rk(vs, K):
    return rank(np.array(vs, dtype=np.int64)) if vs else 0

def build(a, b, c, K=9):
    comps = []; m = 0; mult = collections.defaultdict(int)
    types = [(3, 1)] * a + [(2, 3)] * b + [(1, 9)] * c        # (vector space dimension, multiplicity)
    random.shuffle(types)
    for d, mu in types:
        r = random.random()
        if m == 0:
            pool = []
        elif r < 0.4:
            pool = [tuple(1 if i == j else 0 for i in range(K)) for j in range(m)]
        elif r < 0.8:
            pool = list(random.choice(comps))
        else:
            pool = list(random.choice(comps)) + list(random.choice(comps))
        j = random.randint(0, min(d, rk(pool, K)) if pool else 0)
        basis = []; tries = 0
        while len(basis) < j and tries < 50:
            v = randvec(pool, K); tries += 1
            if rk(basis + [v], K) > len(basis):
                basis.append(v)
        for _ in range(d - len(basis)):
            if m >= K:
                return None
            basis.append(tuple(1 if i == m else 0 for i in range(K))); m += 1
        comps.append(basis)
        for co in itertools.product(range(3), repeat=d):
            if any(co):
                v = tuple(int(x) for x in sum(cc * np.array(bb) for cc, bb in zip(co, basis)) % 3)
                if norm(v) == v:
                    mult[v] += mu
    return mult, m

def code_matrix(mult, k):
    cols = [p[:k] for p, mu in sorted(mult.items()) for _ in range(mu)]
    return np.array(cols, dtype=np.int64).T

def main(data, samples, seed, ns):
    random.seed(seed); files = find_files(data)
    ok = True
    for n in ns:
        classes = collections.defaultdict(set)
        for a in range(4):
            for b in range(4):
                for c in range(5):
                    if 13 * a + 12 * b + 9 * c != n:
                        continue
                    for _ in range(samples):
                        r = build(a, b, c)
                        if r is None:
                            continue
                        mult, k = r
                        G = code_matrix(mult, k)
                        assert G.shape == (k, n) and (weights(G) % 9 == 0).all()
                        i = invariant(G)
                        if i is not None:
                            classes[k].add(i)
        tot = 0
        for k in sorted(classes):
            infile = {invariant(c['G']) for c in load(files, n, k, 9)}
            ok &= classes[k] <= infile
            print('n=%d k=%d: canonical classes %d, in LinCode file %d, table %d%s' % (
                n, k, len(classes[k]), len(classes[k] & infile), T9[k].get(n, 0), '' if classes[k] <= infile else ' NOT IN FILE'))
            tot += len(classes[k])
        print('n=%d: %d canonical classes in total' % (n, tot))
    print('ALL CANONICAL CODES FOUND IN THE FILES' if ok else 'FAILURES')

if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), [int(x) for x in sys.argv[4:]])
