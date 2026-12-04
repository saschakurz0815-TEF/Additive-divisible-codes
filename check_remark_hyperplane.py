"""Remark rem_hyperplane_system: every excluded type of Table table_types_small is either not admissible (its 4-divisible part
2^b 1^c is not realizable, Corollary cor_types_2_1) or has no solution of the hyperplane system for all v with
log2(n+1) <= v <= 3a+2b+c (exact Farkas certificates), except for the types listed in the Remark.
The same system for 4-divisible sets of type 2^b 1^c (hyperplane parts: l lines and a 2-divisible set of b-l+r points, which has
1 or 2 points never) excludes the types 2^1 1^5, 2^3 1^5 and 2^4 1^5.
Usage: python3 check_remark_hyperplane.py
"""
import math
from fractions import Fraction
from lib.hyperplane_system_exact import realizable4, system, farkas, verify

# excluded types of Table table_types_small, written as (a,b,c) for 3^a 2^b 1^c
col3={15:[(2,0,1),(1,1,5),(1,2,2)],16:[(0,1,13)],30:[(3,0,9),(2,1,13),(1,6,5)],31:[(2,0,17),(0,10,1)],32:[(1,0,25),(0,9,5)],
45:[(4,0,17),(2,10,1),(1,11,5)],46:[(3,0,25),(2,9,5),(0,15,1)],47:[(3,0,26),(2,10,3),(1,13,1),(0,15,2)],48:[(2,0,34),(1,12,5)],49:[(1,0,42),(0,15,4)],50:[(1,0,43),(0,11,17)],51:[(1,0,44)]}

# types of the Remark for which the hyperplane system has solutions
EXC = {(45, (1, 11, 5)), (46, (2, 9, 5)), (48, (1, 12, 5)), (49, (1, 0, 42)), (49, (0, 15, 4)), (50, (1, 0, 43)), (50, (0, 11, 17))}

def lp_excluded(a, b, c):
    n = 7 * a + 3 * b + c
    for v in range(math.ceil(math.log2(n + 1)), 3 * a + 2 * b + c + 1):
        kinds, cols, rhs = system(a, b, c, v)
        if not kinds or any(x < 0 for x in rhs):
            continue
        feas, y = farkas(cols, rhs)
        if feas:
            return False
        assert verify(cols, rhs, y)
    return True

def system4(b, c, v):
    n = 3 * b + c; kinds = []
    for l in range(b + 1):
        for r in range(c + 1):
            if (l, r) == (b, c) or (n - (3 * l + (b - l) + r)) % 4 or b - l + r in (1, 2):
                continue
            kinds.append((l, r))
    e = lambda k: Fraction(2) ** (v - k) - 1
    rhs = [2 ** v - 1, b * e(2), c * e(1), b * (b - 1) * e(4), b * c * e(3), c * (c - 1) * e(2)]
    return kinds, [[1, l, r, l * (l - 1), l * r, r * (r - 1)] for l, r in kinds], [Fraction(x) for x in rhs]

ok = True
for (b, c) in [(1, 5), (3, 5), (4, 5)]:
    n = 3 * b + c; res = True
    for v in range(math.ceil(math.log2(n + 1)), 2 * b + c + 1):
        kinds, cols, rhs = system4(b, c, v)
        if not kinds or any(x < 0 for x in rhs):
            continue
        feas, y = farkas(cols, rhs)
        if feas:
            res = False
        else:
            assert verify(cols, rhs, y)
    ok &= res
    print('4-divisible type 2^%d 1^%d: %s' % (b, c, 'excluded by the hyperplane system' if res else 'hyperplane system feasible'))
for n in sorted(col3):
    for (a, b, c) in col3[n]:
        # type 3^a 2^b 1^c, stored as (a, b, c) with 7a+3b+c=n
        adm = realizable4(c, b)
        if not adm:
            res = 'not admissible'
        else:
            res = 'excluded by the hyperplane system' if lp_excluded(a, b, c) else 'hyperplane system feasible'
        listed = (n, (a, b, c)) in EXC
        good = (res != 'hyperplane system feasible') != listed
        ok &= good
        print('n=%d type 3^%d 2^%d 1^%d: %s%s' % (n, a, b, c, res, ' (listed in the Remark)' if listed else ''))
print('ALL OK' if ok else 'FAILURES')
