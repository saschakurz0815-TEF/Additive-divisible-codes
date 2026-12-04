"""8-divisible binary types 3^a 2^b 1^c for 60 <= n <= NMAX: admissible types (Corollary cor_types_2_1), realized
by closure (disjoint sums, derived types) over building blocks, open otherwise.
Usage: python3 types60.py [NMAX]   (default 70)"""
import sys
from functools import lru_cache
NMAX = int(sys.argv[1]) if __name__ == '__main__' and len(sys.argv) > 1 else 70
def len4ok(n): return n in (7, 8) or n >= 14
def type4(m2, m1):           # Corollary cor_types_2_1 (4-divisible 2^{m2} 1^{m1}), (0,0) excluded
    n = m1 + 3 * m2
    if n == 0 or not len4ok(n) or m1 in (1, 2) or (m1, m2) in ((5, 1), (5, 3), (5, 4)): return False
    return True
def type4p(a, b, c):         # 4-divisible type 3^a 2^b 1^c (planes are 4-divisible)
    if 7 * a + 3 * b + c == 0: return False
    return (b, c) == (0, 0) or type4(b, c)
def len8ok(n): return n in (15, 16, 30, 31, 32, 45, 46, 47, 48, 49, 50, 51) or n >= 60
def admissible(a, b, c):
    n = 7 * a + 3 * b + c
    return len8ok(n) and ((b, c) == (0, 0) or type4(b, c))
def types_of(n):
    return [(a, b, n - 7 * a - 3 * b) for a in range(n // 7 + 1) for b in range((n - 7 * a) // 3 + 1)]
BLOCKS = {15: [(1, 0, 8), (0, 5, 0)], 16: [(0, 0, 16)], 31: [(1, 8, 0), (0, 9, 4)], 32: [(0, 8, 8)],
          45: [(3, 8, 0), (2, 9, 4), (1, 10, 8), (0, 15, 0)], 46: [(2, 8, 8), (1, 13, 0), (0, 14, 4)],
          47: [(2, 9, 6), (1, 12, 4), (0, 14, 5)], 48: [(1, 11, 8), (0, 16, 0)], 49: [(0, 14, 7)],
          50: [(0, 10, 20)], 51: [(0, 17, 0)]}
def blocks(n, use_cone=True):
    B = list(BLOCKS.get(n, []))
    if n >= 60: B.append((0, 0, n))                                   # points only
    if n == 63: B += [t for t in types_of(63) if admissible(*t)]        # sets in PG(5,2)
    if n % 3 == 0 and n // 3 >= 20: B.append((0, n // 3, 0))           # field reduction from F4
    if n % 7 == 0 and (n // 7 in (9, 10) or n // 7 >= 12): B.append((n // 7, 0, 0))  # F8 reduction
    if use_cone and n % 16 == 0:
        m = n // 2
        for (al, be, ga) in types_of(m):
            if type4p(al, be, ga): B.append((al, be, m + ga))
    return B
@lru_cache(None)
def realized(n, use_cone=True):
    R = set(blocks(n, use_cone))
    for n1 in range(15, n // 2 + 1):
        n2 = n - n1
        if n2 < 15: continue
        A1 = realized(n1, use_cone); A2 = realized(n2, use_cone)
        for x in A1:
            for y in A2: R.add((x[0] + y[0], x[1] + y[1], x[2] + y[2]))
    # derived types
    stack = list(R)
    while stack:
        a, b, c = stack.pop()
        for t in ((a - 1, b + 1, c + 4), (a - 1, b, c + 7), (a, b - 1, c + 3)):
            if min(t) >= 0 and t not in R: R.add(t); stack.append(t)
    return frozenset(R)
def fmt(t): return '3^%d2^%d1^%d' % t
if __name__ == '__main__':
    for n in range(60, NMAX + 1):
        if not len8ok(n): continue
        adm = [t for t in types_of(n) if admissible(*t)]
        R0 = realized(n, False); R = realized(n, True)
        bad = [t for t in R if not admissible(*t)]
        assert not bad, (n, bad)
        op = [t for t in adm if t not in R]
        new = [t for t in adm if t in R and t not in R0]
        print(f'n={n}: admissible {len(adm)}, realized {len(R)} (new by cone: {len(new)}), open {len(op)}')
        if new: print('   new:', ' '.join(fmt(t) for t in sorted(new)))
        print('   open:', ' '.join(fmt(t) for t in sorted(op)))
        print('   max #planes admissible / realized:', max(t[0] for t in adm), max(t[0] for t in R) if R else None)
