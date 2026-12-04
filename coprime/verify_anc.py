"""Appendix app_N_sets: rebuilds the subspaces of anc_coprime_examples.txt from their bases and counts the coverage of every point.
Usage (in this directory): python3 verify_anc.py"""
import re,itertools
from math import gcd
from functools import reduce
from gf import make_field
blocks=open('anc_coprime_examples.txt').read().split('\n## ')[1:]
for b in blocks:
    lines=b.strip().split('\n'); m=re.match(r'\(q,h,Delta,n\)=\((\d+),(\d+),(\d+),(\d+)\), (\d+)-spaces',lines[0])
    q,h,D,n,k=map(int,m.groups()); v=h+k; add,mul,inv,neg=make_field(q)
    def norm(x):
        f=next(c for c in x if c); i=inv[f]; return tuple(mul[i][c] for c in x)
    cov={}; tot=0
    for L in lines[1:]:
        parts=L.split(); c=int(parts[0]); B=[tuple(int(ch) for ch in s) for s in parts[1:]]
        assert len(B)==k
        pts=set()
        for coef in itertools.product(range(q),repeat=k):
            x=[0]*v
            for a,bv in zip(coef,B):
                x=[add[xi][mul[a][bi]] for xi,bi in zip(x,bv)]
            if any(x): pts.add(norm(x))
        assert len(pts)==(q**k-1)//(q-1)
        for p in pts: cov[p]=cov.get(p,0)+c
        tot+=c
    npts=(q**v-1)//(q-1)
    allc=[cov.get(p,0) for p in itertools.product(range(q),repeat=v) if any(p) and norm(p)==p]
    assert len(allc)==npts
    g=reduce(gcd,[n-c for c in allc])
    print((q,h,D,n),'n ok' if tot==n else 'n BAD','cong ok' if all((c-n)%D==0 for c in allc) else 'BAD', sorted(set(allc)),'gcd of the weights',g)
