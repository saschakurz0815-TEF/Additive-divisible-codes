"""Reading of LinCode output for ternary codes (files n_k_d.3) and invariants of ternary multisets of points.

A LinCode file contains blocks that start with a header line "? k n 3 idx" followed by the k rows of a
generator matrix over {0,1,2}; the line "|AUT|= ..." of a block gives the order of the automorphism group.
The files n_k_3.3 (d=3) and n_k_9.3 (d=9) contain the codes of dimension k and length n (up to equivalence)
whose weights are all divisible by d.
"""
import os, re, collections, itertools
import numpy as np

def find_files(data_dir):
    """Dictionary (n, k, d) -> path for all files n_k_d.3 in data_dir."""
    out = {}
    for fn in os.listdir(data_dir):
        m = re.fullmatch(r'(\d+)_(\d+)_(\d+)\.3', fn)
        if m:
            out[tuple(map(int, m.groups()))] = os.path.join(data_dir, fn)
    return out

def parse(fn):
    """List of dicts with keys k, n, G (k x n numpy matrix mod 3), aut (order of the automorphism group)."""
    codes = []; cur = None
    for line in open(fn):
        s = line.strip()
        m = re.match(r'\?\s*(\d+)\s+(\d+)\s+3', s)
        if m:
            cur = {'k': int(m[1]), 'n': int(m[2]), 'rows': [], 'aut': None}; codes.append(cur); continue
        if cur is None:
            continue
        if len(cur['rows']) < cur['k'] and len(s) == cur['n'] and set(s) <= set('012'):
            cur['rows'].append(s); continue
        m = re.search(r'\|AUT\|=\s*(\d+)', s)
        if m:
            cur['aut'] = int(m[1])
    for c in codes:
        c['G'] = np.array([[int(x) for x in r] for r in c['rows']], dtype=np.int64)
    return codes

_normals = {}
def normals(k):
    """The (3^k-1)/2 non-zero vectors of F_3^k with first non-zero entry 1 (one per hyperplane / codeword up to scalars)."""
    if k not in _normals:
        V = np.array(list(itertools.product(range(3), repeat=k)), dtype=np.int64)[1:]
        first = np.array([next(x for x in v if x) for v in V])
        _normals[k] = V[first == 1]
    return _normals[k]

def weights(G):
    """Array of the weights of the (3^k-1)/2 codewords m*G with m normalized."""
    k, n = G.shape
    return n - ((normals(k) @ G) % 3 == 0).sum(axis=1)

def rank(G):
    A = [list(map(int, r)) for r in G]; r = 0
    for c in range(len(A[0])):
        p = next((i for i in range(r, len(A)) if A[i][c]), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]; iv = A[r][c]            # 1 and 2 are their own inverses mod 3
        A[r] = [x * iv % 3 for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]; A[i] = [(a - f * b) % 3 for a, b in zip(A[i], A[r])]
        r += 1
    return r

def invariant(G):
    """Isomorphism invariant of the code with generator matrix G (k x n), or None if G has a zero column or rank < k.
    It consists of the weight spectrum and, for every column, the sorted list of the weights of the codewords
    that vanish on the column; hence it only depends on the code up to monomial equivalence."""
    k, n = G.shape
    if not G.any(axis=0).all():
        return None
    M = (normals(k) @ G) % 3 == 0               # hyperplanes x columns
    mass = M.sum(axis=1)                          # number of columns in the hyperplane
    if (mass == n).any():
        return None
    keys = sorted(tuple(sorted(mass[M[:, j]].tolist())) for j in range(n))
    return (k, n, tuple(sorted(collections.Counter(mass.tolist()).items())), tuple(keys))

def hyperplane_subcodes(G):
    """Generator matrices of all subcodes of dimension k-1 of the code with generator matrix G (k x n)."""
    k = G.shape[0]
    for f in normals(k):
        p = next(i for i in range(k) if f[i])
        B = []
        for i in range(k):
            if i != p:
                v = [0] * k; v[i] = 1; v[p] = (-f[i]) % 3       # f[p] = 1
                B.append(v)
        yield (np.array(B, dtype=np.int64) @ G) % 3
