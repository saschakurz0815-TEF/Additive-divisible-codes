"""Table table_few_weight: the rows built by Theorem thm_C, Theorem thm_plus_q2 and Proposition prop_ring_family.
For each row the additive code is constructed (fam.py), the weights of all hyperplanes are computed, and the length n, the minimum
distance d and the weight enumerator (exponents = numbers of codewords) are compared with the table.
Usage: python3 check_table_few_weight.py"""
import sys
from fam import thm_C, ring_family, plus_q2, plus_q2_general, weights, total_rank

def enum(F, M, v, q):
    n, W = weights(F, M)
    return n, {w: (q - 1) * m for w, m in sorted(W.items()) if w}, total_rank(F, M) == v

def ring(q, h, c, n):
    """ring_family with the parameter d for which the length is n"""
    from lib8 import gauss
    for d in range(0, 200):
        if (c + d * q ** h) % gauss(q, h) == 0:
            res = ring_family(q, h, c, d)
            if weights(res[0], res[1])[0] == n:
                return res

ROWS = []
def row(name, build, q, n, d, expect):
    ROWS.append((name, build, q, n, d, expect))

row('thm_C q=2 h=2 c=1', lambda: thm_C(2, 2, 1), 2, 25, 8, {8: 3, 16: 12, 24: 16})
row('ring_family q=2 h=2 c=1', lambda: ring(2, 2, 1, 29), 2, 29, 8, {8: 3, 24: 28})
row('ring_family q=2 h=2 c=2', lambda: ring(2, 2, 2, 30), 2, 30, 16, {16: 3, 24: 28})
row('thm_C q=2 h=3 c=1', lambda: thm_C(2, 3, 1), 2, 49, 16, {16: 7, 32: 24, 48: 96})
row('plus_q2 q=2 h=3 c=1', lambda: plus_q2(2, 3, 1), 2, 53, 16, {16: 3, 32: 4, 48: 120})
for c in range(1, 7):
    row('ring_family q=2 h=3 c=%d' % c, lambda c=c: ring(2, 3, c, 120 + c), 2, 120 + c, 16 * c, {16 * c: 7, 112: 120})
for c in range(1, 3):
    row('thm_C q=3 h=2 c=%d' % c, lambda c=c: thm_C(3, 2, c), 3, 108 + c, 27 * c, {27 * c: 8, 81: 72, 108: 162})
for c in range(1, 4):
    row('ring_family q=3 h=2 c=%d' % c, lambda c=c: ring(3, 2, c, 117 + c), 3, 117 + c, 27 * c, {27 * c: 8, 108: 234})
for c in range(1, 4):
    row('thm_C q=4 h=2 c=%d' % c, lambda c=c: thm_C(4, 2, c), 4, 320 + c, 64 * c, {64 * c: 15, 256: 240, 320: 768})
for c in range(1, 5):
    row('ring_family q=4 h=2 c=%d' % c, lambda c=c: ring(4, 2, c, 336 + c), 4, 336 + c, 64 * c, {64 * c: 15, 320: 1008})
row('thm_C q=2 h=4 c=1', lambda: thm_C(2, 4, 1), 2, 97, 32, {32: 15, 64: 48, 96: 448})
row('plus_q2_general q=2 h=4 c=1', lambda: plus_q2_general(2, 4, 1), 2, 101, 32, {32: 3, 64: 12, 96: 496})

if __name__ == '__main__':
    ok = True
    for name, build, q, n, d, expect in ROWS:
        res = build()
        if res is None:
            print(name, 'construction not applicable'); ok = False; continue
        F, M, v = res
        nn, E, full = enum(F, M, v, q)
        good = nn == n and E == expect and min(E) == d and full
        ok &= good
        print('%s: n=%d d=%d enumerator=%s spanning=%s %s' % (name, nn, min(E), E, full, 'ok' if good else 'MISMATCH'), flush=True)
    print('ALL OK' if ok else 'FAILURES')
