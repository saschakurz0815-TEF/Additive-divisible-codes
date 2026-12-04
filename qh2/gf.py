"""Arithmetic of vector spaces over the prime field F_p: points, subspaces, lifted MRD codes (used by the scripts of this directory)."""
import numpy as np, itertools

class Space:
    def __init__(s,p,v):
        s.p,s.v=p,v
        pts=[]
        for c in itertools.product(range(p),repeat=v):
            c=np.array(c)
            nz=np.nonzero(c)[0]
            if len(nz) and c[nz[0]]==1: pts.append(c)
        s.P=np.array(pts,dtype=np.int64)
        s.w=p**np.arange(v)[::-1]
        s.idx=-np.ones(p**v,dtype=np.int64)
        s.idx[s.P@s.w]=np.arange(len(s.P))
        s.inv=[0]+[pow(x,p-2,p) for x in range(1,p)]
    def norm(s,X):
        X=X%s.p
        out=np.empty_like(X)
        for r in range(len(X)):
            nz=np.nonzero(X[r])[0]
            out[r]=(X[r]*s.inv[X[r][nz[0]]])%s.p
        return out
    def ptindex(s,X):
        return s.idx[s.norm(X)@s.w]
    def coeffs(s,k):
        return [np.array(c) for c in itertools.product(range(s.p),repeat=k) if any(c) and c[np.nonzero(c)[0][0]]==1]
    def points_of(s,B):
        B=np.array(B)%s.p
        C=np.array(s.coeffs(len(B)))
        return s.ptindex(C@B)
    def chi(s,B):
        m=np.zeros(len(s.P),dtype=np.int64); m[s.points_of(B)]+=1; return m

def rank(B,p):
    A=np.array(B,dtype=np.int64)%p; r=0; rows,cols=A.shape
    for c in range(cols):
        piv=None
        for i in range(r,rows):
            if A[i,c]%p: piv=i;break
        if piv is None: continue
        A[[r,piv]]=A[[piv,r]]
        A[r]=(A[r]*pow(int(A[r,c]),p-2,p))%p
        for i in range(rows):
            if i!=r and A[i,c]: A[i]=(A[i]-A[i,c]*A[r])%p
        r+=1
        if r==rows: break
    return r

def complement(sub,amb,p):
    # vectors from amb extending sub to span(amb)
    cur=[np.array(x)%p for x in sub]; out=[]
    for x in amb:
        if rank(cur+[x],p)>len(cur): cur.append(np.array(x)%p); out.append(np.array(x)%p)
    return out

def nullspace(B,p,v):
    # vectors x with B x = 0
    A=np.array(B,dtype=np.int64)%p
    rows=len(A); A=A.copy(); pivcols=[]; r=0
    for c in range(v):
        piv=None
        for i in range(r,rows):
            if A[i,c]%p: piv=i;break
        if piv is None: continue
        A[[r,piv]]=A[[piv,r]]
        A[r]=(A[r]*pow(int(A[r,c]),p-2,p))%p
        for i in range(rows):
            if i!=r and A[i,c]: A[i]=(A[i]-A[i,c]*A[r])%p
        pivcols.append(c); r+=1
        if r==rows: break
    free=[c for c in range(v) if c not in pivcols]
    N=[]
    for f in free:
        x=np.zeros(v,dtype=np.int64); x[f]=1
        for i,c in enumerate(pivcols): x[c]=(-A[i,f])%p
        N.append(x)
    return N

def irreducible(p,m):
    for c in itertools.product(range(p),repeat=m):
        poly=list(c)+[1]  # coeffs low..high
        if is_irred(poly,p): return poly
def polymod(a,f,p):
    a=a[:]
    while len(a)>=len(f):
        if a[-1]%p:
            c=a[-1]*pow(f[-1],p-2,p)%p
            for i in range(len(f)):
                a[len(a)-len(f)+i]=(a[len(a)-len(f)+i]-c*f[i])%p
        a.pop()
    return a
def is_irred(f,p):
    m=len(f)-1
    for d in range(1,m//2+1):
        for c in itertools.product(range(p),repeat=d):
            g=list(c)+[1]
            # divide f by g
            r=polymod(f[:],g,p)
            if all(x%p==0 for x in r): return False
    return True
def companion(f,p):
    m=len(f)-1; C=np.zeros((m,m),dtype=np.int64)
    for i in range(1,m): C[i,i-1]=1
    for i in range(m): C[i,m-1]=(-f[i])%p
    return C

def field_mats(p,m):
    """all multiplication matrices of GF(p^m) in polynomial basis"""
    if m==1: return [np.array([[a]]) for a in range(p)]
    f=irreducible(p,m); C=companion(f,p)
    pows=[np.eye(m,dtype=np.int64)]
    for i in range(1,m): pows.append((pows[-1]@C)%p)
    mats=[]
    for c in itertools.product(range(p),repeat=m):
        M=sum(ci*Pi for ci,Pi in zip(c,pows))%p if any(c) else np.zeros((m,m),dtype=np.int64)
        mats.append(np.array(M)%p)
    return mats

def mrd(Sm,W,p,Sa=()):
    """Lifted MRD code: Sm is a basis (dim m') of a complement of Sa in S_m, W a basis (dim h') of a complement of S_m in S_i.
    Returns the bases of the q^{m'} subspaces Sa + <w_k + sum_l M[l,k] Sm_l : k> obtained from the matrices M of an MRD code."""
    mp=len(Sm); hp=len(W)
    assert mp>=hp
    mats=field_mats(p,mp)
    out=[]
    for M in mats:
        rows=[]
        for k in range(hp):
            e=np.zeros(mp,dtype=np.int64); e[k]=1
            c=(M@e)%p
            rows.append((np.array(W[k])+sum(int(c[l])*np.array(Sm[l]) for l in range(mp)))%p)
        out.append(np.array(list(Sa)+rows)%p)
    return out
