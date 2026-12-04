"""Exact test which 9-divisible ternary codes are canonical, i.e. sums of planes (multiplicity 1), 3-fold lines and 9-fold points.
Usage: python3 exact_canonical.py DATA_DIR n1 n2 ...
For every code of the files n_k_9.3 (and for the 5-dimensional codes missing in the files, see check_lincode3.py) the multiset of
points is decomposed by an exhaustive search: the smallest remaining point is covered by a 9-fold point, by a 3-fold line or by a plane
whose points all lie in the remaining support.  The output gives, for every n and k, the number of canonical codes and the table value.
"""
import sys, itertools, collections
from lincode3 import find_files
from check_lincode3 import T9, load, missing_k5

def points(G):
    k, n = G.shape
    mult = collections.Counter()
    for j in range(n):
        v = tuple(int(x) for x in G[:, j])
        f = next(x for x in v if x)
        mult[tuple((x * f) % 3 for x in v)] += 1
    return mult

def span_points(gens):
    """normalized points of the subspace spanned by gens"""
    out = set()
    for co in itertools.product(range(3), repeat=len(gens)):
        if any(co):
            v = [sum(c * g[i] for c, g in zip(co, gens)) % 3 for i in range(len(gens[0]))]
            if any(v):
                f = next(x for x in v if x)
                out.add(tuple((x * f) % 3 for x in v))
    return frozenset(out)

def is_canonical(mult):
    supp = sorted(mult)
    lines = {}; planes = {}
    sset = set(supp)
    def line(p, q):
        key = (p, q)
        if key not in lines:
            lines[key] = span_points([p, q])
        return lines[key]
    def plane(p, q, r):
        return span_points([p, q, r])
    # all lines / planes contained in the support, found once
    L = set(); E = set()
    for p, q in itertools.combinations(supp, 2):
        l = line(p, q)
        if l <= sset:
            L.add(l)
    for p, q, r in itertools.combinations(supp, 3):
        e = plane(p, q, r)
        if len(e) == 13 and e <= sset:
            E.add(e)
    L = [l for l in L if len(l) == 4]; E = list(E)
    through_L = collections.defaultdict(list); through_E = collections.defaultdict(list)
    for l in L:
        for p in l: through_L[p].append(l)
    for e in E:
        for p in e: through_E[p].append(e)
    seen = set()
    def rec(state):
        key = tuple(sorted(state.items()))
        if not key:
            return True
        if key in seen:
            return False
        seen.add(key)
        p = key[0][0]
        if state[p] >= 9:
            s = dict(state); s[p] -= 9
            if s[p] == 0: del s[p]
            if rec(s): return True
        for l in through_L[p]:
            if all(state.get(x, 0) >= 3 for x in l):
                s = dict(state)
                for x in l:
                    s[x] -= 3
                    if s[x] == 0: del s[x]
                if rec(s): return True
        for e in through_E[p]:
            if all(state.get(x, 0) >= 1 for x in e):
                s = dict(state)
                for x in e:
                    s[x] -= 1
                    if s[x] == 0: del s[x]
                if rec(s): return True
        return False
    return rec(dict(mult))

def main(data, ns):
    files = find_files(data)
    for n in ns:
        tot = 0; tab = 0
        extra = {5: list(missing_k5(files, n).values())} if n in (39, 42) else {}
        for k in range(1, 10):
            mats = [c['G'] for c in load(files, n, k, 9)] + extra.get(k, [])
            if not mats:
                continue
            can = sum(is_canonical(points(G)) for G in mats)
            print('n=%d k=%d: %d codes, %d canonical, table %d' % (n, k, len(mats), can, T9[k].get(n, 0)))
            tot += can; tab += len(mats)
        print('n=%d: %d of %d codes canonical' % (n, tot, tab))

if __name__ == '__main__':
    main(sys.argv[1], [int(x) for x in sys.argv[2:]])
