"""Number of projective codes in LinCode output files, by dimension.
Usage: python3 lincode_counts.py DATA_DIR n d k1 k2 ...
Counts, for each k, the codes in the file *n_k_d.2 that are projective (full rank, distinct non-zero
columns) and checks that all weights are divisible by d.
Examples used in the paper: n=21, d=4, k=6..9 gives 2, 7, 9, 6 (there is no file for k=10); n=14, d=4 gives one code for k=6.
"""
import sys
from lib.lincode import find, parse, is_projective, weights
data, n, d = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
for k in map(int, sys.argv[4:]):
    try:
        fn = find(data, n, k, d)
    except FileNotFoundError as e:
        print(k, 'no file'); continue
    cs = parse(fn); proj = [c for c in cs if is_projective(c)]
    assert all(c['k'] == k and c['n'] == n for c in cs)
    assert all(w % d == 0 for c in proj for w in weights(c))
    print('[%d,%d]: %d codes in the file, %d projective' % (n, k, len(cs), len(proj)))
