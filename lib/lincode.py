"""Reading of LinCode output files and elementary tools for binary codes.

A LinCode file contains blocks that start with a header line "? k n d ..." followed by the k
rows of a generator matrix.  Columns are encoded as integers (bit i = entry in row i).
"""
import glob, os, re, collections

def find(data_dir, n, k, d):
    """Path of the LinCode output for [n,k]_2 codes (file name ends with n_k_d.2, d the minimum distance;
    the runs of the paper use d equal to the divisibility constant and enumerate the codes with all weights divisible by d)."""
    hits = glob.glob(os.path.join(data_dir, '*%d_%d_%d.2' % (n, k, d)))
    if len(hits) != 1:
        raise FileNotFoundError('expected exactly one file *%d_%d_%d.2 in %s, found %d' % (n, k, d, data_dir, len(hits)))
    return hits[0]

def parse(fn):
    """List of dicts with keys k, n, rows (strings of 0/1) for all codes of the file."""
    codes = []; cur = None
    with open(fn) as f:
        for line in f:
            s = line.strip()
            m = re.match(r'\?\s*(\d+)\s+(\d+)', s)
            if m:
                cur = {'k': int(m.group(1)), 'n': int(m.group(2)), 'rows': []}
                codes.append(cur)
            elif cur is not None and len(cur['rows']) < cur['k'] and re.fullmatch(r'[01]+', s) and len(s) == cur['n']:
                cur['rows'].append(s)
    return codes

def columns(code):
    k, n = code['k'], code['n']
    return [sum(int(code['rows'][i][j]) << i for i in range(k)) for j in range(n)]

def rank(vectors):
    basis = []
    for r in vectors:
        for x in basis:
            r = min(r, r ^ x)
        if r:
            basis.append(r)
    return len(basis)

def is_projective(code):
    cl = columns(code)
    return 0 not in cl and len(set(cl)) == len(cl) and rank([int(r, 2) for r in code['rows']]) == code['k']

def weights(code):
    """Counter of the weights of all non-zero codewords."""
    cl = columns(code); w = collections.Counter()
    for m in range(1, 1 << code['k']):
        w[sum(bin(m & x).count('1') & 1 for x in cl)] += 1
    return w
