"""Small finite fields GF(q), q in {2,3,4,5,7,8,9}, with elements 0..q-1 (used by verify_anc.py)."""
import itertools
def make_field(q):
    pr={4:(2,[1,1,1]),8:(2,[1,1,0,1]),9:(3,[2,2,1])}  # poly coeffs low->high: 4: x^2+x+1, 8: x^3+x+1, 9: x^2+2x+2 (primitive)
    if q in (2,3,5,7):
        add=[[ (a+b)%q for b in range(q)] for a in range(q)]
        mul=[[ (a*b)%q for b in range(q)] for a in range(q)]
    else:
        p,poly=pr[q]; e=len(poly)-1
        def tovec(a): return [(a//p**i)%p for i in range(e)]
        def toint(v): return sum(c*p**i for i,c in enumerate(v))
        add=[[toint([(x+y)%p for x,y in zip(tovec(a),tovec(b))]) for b in range(q)] for a in range(q)]
        def pm(a,b):
            va,vb=tovec(a),tovec(b); r=[0]*(2*e-1)
            for i,x in enumerate(va):
                for j,y in enumerate(vb): r[i+j]=(r[i+j]+x*y)%p
            for k in range(2*e-2,e-1,-1):
                c=r[k]
                if c:
                    for i in range(e+1): r[k-e+i]=(r[k-e+i]-c*poly[i])%p
            return toint(r[:e])
        mul=[[pm(a,b) for b in range(q)] for a in range(q)]
    inv=[None]+[next(b for b in range(1,q) if mul[a][b]==1) for a in range(1,q)]
    neg=[next(b for b in range(q) if add[a][b]==0) for a in range(q)]
    return add,mul,inv,neg
class Geo:
    def __init__(s,q,v):
        s.q,s.v=q,v; s.add,s.mul,s.inv,s.neg=make_field(q)
        s.points=[]; s.idx={}
        for vec in itertools.product(range(q),repeat=v):
            if any(vec):
                f=next(c for c in vec if c)
                if f==1: s.idx[vec]=len(s.points); s.points.append(vec)
    def norm(s,vec):
        f=next(c for c in vec if c); i=s.inv[f]
        return tuple(s.mul[i][c] for c in vec)
    def lin(s,a,x,b,y):
        return tuple(s.add[s.mul[a][xi]][s.mul[b][yi]] for xi,yi in zip(x,y))
    def span_pts(s,basis):
        vecs={tuple([0]*s.v)}
        for b in basis:
            new=set()
            for w in vecs:
                for c in range(s.q): new.add(s.lin(1,w,c,b))
            vecs=new
        return frozenset(s.idx[s.norm(w)] for w in vecs if any(w))
    def subspaces(s,k):
        q,v=s.q,s.v; res=[]
        for piv in itertools.combinations(range(v),k):
            free=[(r,c) for r in range(k) for c in range(v) if c>piv[r] and c not in piv]
            for vals in itertools.product(range(q),repeat=len(free)):
                rows=[[0]*v for _ in range(k)]
                for r in range(k): rows[r][piv[r]]=1
                for (r,c),x in zip(free,vals): rows[r][c]=x
                res.append(s.span_pts([tuple(r) for r in rows]))
        return res
