"""Table table_types_60_70 (Appendix app_types_60_70): for 60 <= n <= 70 the admissible types 3^a 2^b 1^c (7a+3b+c=n, the 4-divisible part
2^b 1^c realizable by Corollary cor_types_2_1), the realized types, the excluded types and the open types.
Realized: building blocks of types60.py (disjoint sums, field reductions, cone construction, derived types), the verified 8-divisible
sets of verified_hits.json / data_types.json (random symmetric-difference search, checked by verify_hits.py and verify_data.py),
and plane gluing (S Delta B for 8-divisible S, B with <S> cap <B> = E a plane that is a part of both: type (a1+a2-2, b1+b2, c1+c2)).
Excluded: no non-negative solution of the hyperplane system of Remark rem_hyperplane_system (exact Farkas certificates, lib/),
the type 3^6 2^5 1^7 (Lemma lemma_n64), and all types from which an excluded type is derived.
Usage: python3 status_table.py   (about 3 minutes)"""
import sys, os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import types60 as T
from functools import lru_cache
from lib.hyperplane_system_exact import system, farkas, verify

HITS = {}
for fn in ('verified_hits.json', 'data_types.json'):
    for k, v in json.load(open(os.path.join(HERE, fn))).items():
        HITS.setdefault(k, []).extend(tuple(t) for t in v)

DER = lambda a, b, c: ((a - 1, b + 1, c + 4), (a - 1, b, c + 7), (a, b - 1, c + 3))

@lru_cache(None)
def realized(n):
    if n < 15: return frozenset()
    R = set(T.blocks(n, True)) | set(HITS.get(str(n), []))
    for n1 in range(15, n // 2 + 1):
        n2 = n - n1
        if n2 < 15: continue
        for x in realized(n1):
            for y in realized(n2): R.add((x[0] + y[0], x[1] + y[1], x[2] + y[2]))
    for n1 in range(15, n + 14 - 15 + 1):
        n2 = n + 14 - n1
        if n2 < n1 or n2 < 15 or n1 >= n or n2 >= n: continue
        for x in realized(n1):
            if x[0] == 0: continue
            for y in realized(n2):
                if y[0] == 0: continue
                R.add((x[0] + y[0] - 2, x[1] + y[1], x[2] + y[2]))
    stack = list(R)
    while stack:
        t = stack.pop()
        for d in DER(*t):
            if min(d) >= 0 and d not in R: R.add(d); stack.append(d)
    return frozenset(R)

def hyperplane_excluded(n, a, b, c):
    for v in range(math.ceil(math.log2(n + 1)), 3 * a + 2 * b + c + 1):
        kinds, cols, rhs = system(a, b, c, v)
        if not kinds or any(x < 0 for x in rhs): continue
        feas, y = farkas(cols, rhs)
        if feas: return False
        assert verify(cols, rhs, y)
    return True

# rows of Table table_types_60_70 of the paper: n: (admissible, realized, excluded, open, max m3 realized, max m3 not excluded)
PAPER = {60: (92, 75, 7, 10, 4, 5), 61: (93, 62, 14, 17, 3, 4), 62: (95, 65, 16, 14, 3, 4), 63: (105, 105, 0, 0, 9, 9),
         64: (107, 98, 6, 3, 8, 8), 65: (107, 83, 4, 20, 7, 7), 66: (110, 105, 4, 1, 6, 6), 67: (114, 89, 7, 18, 5, 6),
         68: (115, 68, 6, 41, 4, 6), 69: (119, 54, 6, 59, 3, 6), 70: (128, 66, 1, 61, 10, 10)}
bad = 0
print('n | admissible | realized | excluded | open | max m3 realized | max m3 not excluded')
for n in range(60, 71):
    if not T.len8ok(n): continue
    adm = [t for t in T.types_of(n) if T.admissible(*t)]
    R = set(realized(n))
    assert all(t in adm for t in R)
    E = {t for t in adm if t not in R and hyperplane_excluded(n, *t)}
    if n == 64: E.add((6, 5, 7))
    for t in sorted(adm, key=lambda t: -t[2]):          # derived closure
        if t not in E and t not in R and any(d in E for d in DER(*t)): E.add(t)
    assert not (E & R), (n, E & R)
    op = [t for t in adm if t not in R and t not in E]
    row = (len(adm), len(R), len(E), len(op), max(t[0] for t in R), max(t[0] for t in adm if t not in E))
    ok = row == PAPER[n]; bad += not ok
    print(n, '|', ' | '.join(map(str, row)), '|', 'agrees with the paper' if ok else 'DIFFERS from the paper %s' % (PAPER[n],), flush=True)
    if n == 68: print('   excluded types for n=68:', sorted(E))
    if n == 64: print('   open types for n=64:', sorted(op))
print('rows differing from the paper:', bad)
