"""Projective codes of LinCode output files.

Usage: python3 filter_projective.py RAW_DIR OUT_DIR n k [k ...]

For every k the file n_k_8.2 in RAW_DIR (LinCode output of the [n,k]_2 codes with all weights divisible by 8)
is read, and the projective codes, i.e., the codes without zero columns and repeated columns, are written
in the same format to n_k_8.2 in OUT_DIR. All weights of the written codes are checked to be divisible by 8,
and the written file is read again to compare the number of codes.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lib'))
import lincode as L

D = 8

def all_weights_divisible(code, d=D):
    k, n = code['k'], code['n']
    cols = np.array(L.columns(code), dtype=np.int64)
    m = np.arange(1, 1 << k, dtype=np.int64)
    par = np.zeros((len(m), n), dtype=np.int64)
    for j in range(n):
        v = m & cols[j]
        b = np.zeros_like(v)
        while v.any():
            b ^= v & 1
            v >>= 1
        par[:, j] = b
    return bool((par.sum(axis=1) % d == 0).all())

def main(raw_dir, out_dir, n, ks):
    os.makedirs(out_dir, exist_ok=True)
    for k in ks:
        codes = L.parse(L.find(raw_dir, n, k, D))
        proj = [c for c in codes if L.is_projective(c)]
        assert all(all_weights_divisible(c) for c in proj)
        fn = os.path.join(out_dir, '%d_%d_%d.2' % (n, k, D))
        with open(fn, 'w') as f:
            for i, c in enumerate(proj, 1):
                f.write('?%d %d 2 %d\n' % (k, n, i))
                f.write('\n'.join(c['rows']) + '\n\n')
        assert len(L.parse(fn)) == len(proj)
        print('n=%d k=%d: %d codes, %d projective' % (n, k, len(codes), len(proj)), flush=True)

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), [int(x) for x in sys.argv[4:]])
