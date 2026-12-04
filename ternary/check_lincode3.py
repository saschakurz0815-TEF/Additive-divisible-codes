"""Checks of the LinCode enumerations behind Tables table_3_divisible and table_9_divisible.
Usage: python3 check_lincode3.py DATA_DIR
DATA_DIR contains the files n_k_3.3 and n_k_9.3 (from raw/lincode_raw_ternary.tar.xz).
For every cell (n,k) of the two tables the script reads the LinCode file, checks that n and k are as stated, that every
code has rank k and no zero column, that all weights are divisible by 3 resp. 9, that no two codes of a file have the
same invariant and the same |AUT|, and compares the number of codes with the table (and the column sums).
For k=5 and 9-divisible codes the files miss one class for n=39 and one for n=42: these are the 5-dimensional
subcodes of the 6-dimensional codes of the same length that have no zero column and are not in the file.
They are recomputed here and compared with k5_reconstructed.txt, which contains one generator matrix for each of them.
"""
import sys, os, collections
from lincode3 import *

T3 = {1: {3: 1, 6: 1, 9: 1, 12: 1}, 2: {4: 1, 6: 1, 7: 1, 8: 1, 9: 2, 10: 2, 11: 1, 12: 4, 13: 3},
      3: {7: 1, 8: 1, 9: 3, 10: 4, 11: 5, 12: 10, 13: 15}, 4: {8: 1, 9: 1, 10: 3, 11: 5, 12: 16, 13: 26},
      5: {11: 3, 12: 7, 13: 17}, 6: {12: 3, 13: 4}}
S3 = {3: 1, 4: 1, 5: 0, 6: 2, 7: 2, 8: 3, 9: 7, 10: 9, 11: 14, 12: 41, 13: 65}
N9 = [9, 12, 13, 18, 21, 22, 24, 25, 26, 27, 30, 31, 33, 34, 35, 36, 37, 38, 39, 40, 42, 43, 44]
rows9 = {1: "9 18 27 36", 2: "12 18 21 24 27*2 30*2 33 36*4 39*3 42*2",
         3: "13 21 22 24 25 26 27*3 30*4 31*2 33*5 34*2 35 36*10 37*2 38 39*15 40*6 42*17 43*6 44*2",
         4: "22 24 25 26 27*3 30*3 31*3 33*5 34*5 35*4 36*22 37*7 38*6 39*34 40*25 42*52 43*32 44*14",
         5: "25 26 27 31 33*3 34*4 35*4 36*13 37*10 38*12 39*41 40*40 42*44 43*40 44*22",
         6: "26 34 35*3 36*4 37*3 38*10 39*23 40*30 42*15 43*16 44*17",
         7: "35 37 38*3 39*8 40*10 43*3 44*6", 8: "38 39*2 40 44", 9: "39"}
T9 = {}
for k, s in rows9.items():
    T9[k] = {}
    for t in s.split():
        n, _, m = t.partition('*'); T9[k][int(n)] = int(m or 1)
S9 = {9: 1, 12: 1, 13: 1, 18: 2, 21: 2, 22: 2, 24: 3, 25: 3, 26: 4, 27: 10, 30: 9, 31: 6, 33: 14, 34: 12, 35: 13, 36: 54,
      37: 23, 38: 33, 39: 127, 40: 112, 42: 130, 43: 97, 44: 62}

def load(files, n, k, d):
    return parse(files[(n, k, d)]) if (n, k, d) in files else []

def check_cell(codes, n, k, d):
    ok = True; seen = set()
    for c in codes:
        G = c['G']
        ok &= G.shape == (k, n) and rank(G) == k and bool(G.any(axis=0).all())
        ok &= bool((weights(G) % d == 0).all())
        key = (invariant(G), c['aut']); ok &= key not in seen; seen.add(key)
    return ok

def missing_k5(files, n):
    """Invariants (with a generator matrix) of the 5-dimensional subcodes of the 6-dimensional 9-divisible codes of
    length n without zero column that are not in the file n_5_9.3."""
    file5 = {invariant(c['G']) for c in load(files, n, 5, 9)}
    found = {}
    for c in load(files, n, 6, 9):
        for S in hyperplane_subcodes(c['G']):
            i = invariant(S)
            if i is not None and i not in file5 and i not in found:
                found[i] = S
    return found

def main(data):
    files = find_files(data)
    extra = {}
    ex = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'k5_reconstructed.txt')
    for c in parse(ex):
        extra.setdefault(c['n'], []).append(c)
    allok = True
    for d, T, S, ns in ((3, T3, S3, range(3, 14)), (9, T9, S9, N9)):
        print('%d-divisible codes (n:number of codes)' % d)
        colsum = collections.Counter()
        for k in sorted(T):
            line = []
            for n in sorted(T[k]):
                codes = load(files, n, k, d)
                cnt = len(codes) + (len(extra.get(n, [])) if (d, k) == (9, 5) else 0)
                good = check_cell(codes, n, k, d) and cnt == T[k][n]
                allok &= good; colsum[n] += cnt
                line.append('%d:%d%s' % (n, cnt, '' if good else ' FAIL'))
            print(' k=%d  %s' % (k, '  '.join(line)))
        row = {n: colsum[n] for n in ns}
        good = row == S; allok &= good
        print(' sums ', '  '.join('%d:%d' % (n, row[n]) for n in ns), 'ok' if good else 'FAIL')
    print('k=5, 9-divisible: classes missing in the files, recomputed from the 6-dimensional codes')
    for n in sorted(T9[5]):
        found = missing_k5(files, n)
        stored = {invariant(c['G']) for c in extra.get(n, [])}
        good = set(found) == stored; allok &= good
        print(' n=%d: %d missing, k5_reconstructed.txt has %d %s' % (n, len(found), len(stored), 'ok' if good else 'FAIL'))
    print('ALL OK' if allok else 'FAILURES')

if __name__ == '__main__':
    main(sys.argv[1])
