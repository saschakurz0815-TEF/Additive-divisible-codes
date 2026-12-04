"""Proposition prop_25_38: a 12-divisible multiset of 25 solids in PG(5,2) with weights 12^1 24^62 and a 12-divisible multiset of
38 solids in PG(6,2) with weights 24^1 36^126.
n=25: the 25 lines of the proof (the line l=<e1,e2>, the 12 lines through X=e1 in S_1 or S_2, and 4 further lines of a line spread of
 each of S_3, S_4, S_5, where S_1..S_5 are the solids through l of a line spread of PG(5,2)/l) are built and the point coverage
 (X 13 times, every other point once) is checked; the solids are the orthogonal complements (standard dot product).
n=38: file anc_solids_n38_PG6_2.txt, a Python literal list of (point set, multiplicity); points are the integers 1..127 (bit vectors).
In both cases it is checked that every member is a solid (4-dimensional subspace, 15 points) and the weight of every hyperplane
(number of members not contained in it) is computed."""
import ast
def check(mem, v, label):
    def is_sub(U): return len(U) == 15 and all((a ^ b) in U for a in U for b in U if a != b)
    assert all(is_sub(U) for U in mem)
    n = len(mem); W = {}
    for a in range(1, 1 << v):
        H = {p for p in range(1, 1 << v) if bin(p & a).count('1') % 2 == 0}
        w = n - sum(1 for U in mem if U <= H)
        W[w] = W.get(w, 0) + 1
    print(label, ': n =', n, ', weights', dict(sorted(W.items())), ', all divisible by 12:', all(w % 12 == 0 for w in W))

def span(vs):
    S = {0}
    for x in vs: S |= {y ^ x for y in S}
    return S
def dot(a, b): return bin(a & b).count('1') % 2
def perp(U, v): return frozenset(p for p in range(1, 1 << v) if all(dot(p, u) == 0 for u in U))
def n25():
    v = 6; e = [1 << i for i in range(v)]
    l = span([e[0], e[1]]) - {0}; X = e[0]
    # a line spread of the quotient PG(3,2) = <e3..e6> by exact cover
    Q = [x << 2 for x in range(1, 16)]                      # representatives of the points of the quotient
    lines_Q = {frozenset(span([a, b]) - {0}) for a in Q for b in Q if a != b}
    def cover(chosen, covered):
        if len(covered) == 15: return chosen
        p = min(set(Q) - covered)
        for L in lines_Q:
            if p in L and not (L & covered):
                r = cover(chosen + [L], covered | L)
                if r: return r
        return None
    spread = cover([], set())
    assert spread is not None and len(spread) == 5
    lines = [frozenset(l)]
    def lines_through_in(S, P):   # lines (2-dim subspaces) through the point P inside the subspace S (set of vectors incl. 0)
        res = set()
        for y in S:
            if y not in (0, P): res.add(frozenset({P, y, P ^ y}))
        return res
    Ss = []
    for L in spread:
        Ss.append(span([e[0], e[1]] + sorted(L)[:2]))    # solid S_i = l + the plane of the quotient line (as vector space of dim 4)
    assert all(len(S) == 16 for S in Ss)
    for S in Ss[:2]: lines += [L for L in lines_through_in(S, X) if L != frozenset(l)]
    for S in Ss[2:]:
        # a line spread of the solid S containing l: exact cover of the 15 points of S
        pts = S - {0}
        sublines = {frozenset({a, b, a ^ b}) for a in pts for b in pts if a != b}
        def cov(chosen, covered):
            if len(covered) == 15: return chosen
            p = min(pts - covered)
            for L in sublines:
                if p in L and not (L & covered):
                    r = cov(chosen + [L], covered | L)
                    if r: return r
            return None
        sp = cov([frozenset(l)], set(l))
        assert sp is not None
        lines += [L for L in sp if L != frozenset(l)]
    assert len(lines) == 25
    cover_count = {p: sum(1 for L in lines if p in L) for p in range(1, 1 << v)}
    print('n=25: coverage of X =', cover_count[X], ', all other points:', sorted(set(c for p, c in cover_count.items() if p != X)))
    return [perp(L, v) for L in lines]
check(n25(), 6, 'n=25 (PG(5,2))')
sol = ast.literal_eval(open('anc_solids_n38_PG6_2.txt').read().replace('np.int64', ''))
mem = []
for U, c in sol: mem += [frozenset(U)] * int(c)
check(mem, 7, 'n=38 (PG(6,2))')
