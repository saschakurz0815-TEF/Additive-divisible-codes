"""Lemma lemma_n64 (n=64, type 3^6 2^5 1^7): the system of Remark rem_hyperplane_system is infeasible
for v=7, and for 8<=v<=35 once the columns of hyperplanes with S(H)=56 are removed.
Usage: python3 n64_weight8.py   (exact arithmetic, Farkas certificates verified)"""
from lib import hyperplane_system_exact as H
a, b, c = 6, 5, 7
def S(k):
    p, l, r = k
    return 7*p + 3*(a-p) + 3*l + (b-l) + r
kinds, cols, rhs = H.system(a, b, c, 7)
feas, y = H.farkas(cols, rhs); assert not feas and H.verify(cols, rhs, y)
print('v=7: system infeasible')
out = []
for v in range(8, 36):
    kinds, cols, rhs = H.system(a, b, c, v)
    keep = [i for i, k in enumerate(kinds) if S(k) != 56]
    cols2 = [cols[i] for i in keep]
    feas, y = H.farkas(cols2, rhs)
    if not feas: assert H.verify(cols2, rhs, y)
    out.append((v, feas))
print('feasible without S(H)=56:', [v for v, f in out if f], '| infeasible for', len([1 for v, f in out if not f]), 'values of v in 8..35')
