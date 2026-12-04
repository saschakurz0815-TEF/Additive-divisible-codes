"""Check of every hit file: S is 8-divisible (all hyperplanes of the ambient space),
the parts are planes/lines/points, pairwise disjoint, contained in S; the claimed type follows
(a' >= a planes, b'+(a'-a) >= b lines, rest points)."""
import os, ast
HERE=os.path.dirname(os.path.abspath(__file__)); HITS=os.path.join(HERE,'hits')
def isub(X):
    X=set(X)
    return all((x^y) in X for x in X for y in X if x!=y) and len(X) in (1,3,7,15)
res={}
for fn in sorted(os.listdir(HITS)):
    if not fn.startswith('hit_'): continue
    n,a,b,c=map(int,fn[4:-4].split('_'))
    L=open(os.path.join(HITS,fn)).read().split('\n')
    S=ast.literal_eval(L[0]); parts=ast.literal_eval(L[1])
    assert len(S)==len(set(S))==n
    V=max(S).bit_length()
    for u in range(1,1<<V):
        k=sum(1 for p in S if bin(p&u).count('1')%2==0)
        assert (n-k)%8==0,(fn,u)
    U=set()
    for X in parts:
        assert isub(X) and len(X) in (3,7),fn
        assert not (U&set(X)); U|=set(X)
    assert U<=set(S)
    ap=sum(1 for X in parts if len(X)==7); bl=sum(1 for X in parts if len(X)==3)
    assert ap>=a and bl+(ap-a)>=b and 7*a+3*b+c==n
    res.setdefault(n,[]).append((a,b,c))
    print(fn,'OK  V=%d planes=%d lines=%d'%(V,ap,bl))
import json; json.dump({str(k):v for k,v in res.items()},open(os.path.join(HERE,'verified_hits.json'),'w'))
