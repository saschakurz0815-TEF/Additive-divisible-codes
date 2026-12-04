"""Verification of constructions_64_69.txt: 8-divisibility over all hyperplanes of PG(V-1,2),
planes/lines are subspaces, pairwise disjoint, inside S.  Writes the packing types to data_types.json."""
import ast, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
txt=open(os.path.join(HERE,'constructions_64_69.txt')).read().split('\n\n')
out={}
for blk in txt:
    L=[l for l in blk.split('\n') if l and not l.startswith('#')]
    if not L: continue
    head=L[0].split(); n=int(head[0][2:]); V=int(head[1][2:])
    S=ast.literal_eval(L[1][2:]); P=ast.literal_eval(L[2][7:]); Ls=ast.literal_eval(L[3][6:])
    assert len(set(S))==n==len(S) and max(S)<(1<<V)
    for u in range(1,1<<V):
        assert (n-sum(1 for p in S if bin(p&u).count('1')%2==0))%8==0
    used=set()
    for X in P+Ls:
        X=set(X); assert len(X) in (3,7) and all(x^y in X for x in X for y in X if x!=y)
        assert not used&X and X<=set(S); used|=X
    t=(len(P),len(Ls),n-7*len(P)-3*len(Ls))
    out.setdefault(str(n),[]).append(t); print(n,V,t,'OK')
json.dump(out,open(os.path.join(HERE,'data_types.json'),'w'))
