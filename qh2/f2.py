"""Helper functions for run_f2.py, run_pack.py and run_qh.py: multisets of subspaces over F_p, hyperplane counts, enumeration of subspaces."""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from gf import *

def e(v,i):
    x=np.zeros(v,dtype=np.int64); x[i]=1; return x
def S(v,k): return [e(v,i) for i in range(k)]
def qb(n,q): return (q**n-1)//(q-1)

def weights(sp,members,h):
    """members: list of (basis,mult); returns array of number of members in each hyperplane"""
    p=sp.p; Y=sp.P.T  # v x H
    cnt=np.zeros(len(sp.P),dtype=np.int64)
    bases=[np.array(b) for b,_ in members]; mult=np.array([m for _,m in members])
    for b,m in members:
        assert len(b)==h and rank(b,p)==h
        z=np.all((b@Y)%p==0,axis=0)
        cnt+=m*z
    return cnt

def pointmult(sp,members):
    m=np.zeros(len(sp.P),dtype=np.int64)
    for b,mu in members:
        m[sp.points_of(b)]+=mu
    return m

def all_subspaces_dim(sp,amb,k):
    """all k-dim subspaces of span(amb) as bases (via RREF uniqueness)"""
    p=sp.p; d=len(amb); A=np.array(amb)
    res=[]
    for piv in itertools.combinations(range(d),k):
        free=[(r,c) for r in range(k) for c in range(d) if c>piv[r] and c not in piv]
        for vals in itertools.product(range(p),repeat=len(free)):
            M=np.zeros((k,d),dtype=np.int64)
            for r in range(k): M[r,piv[r]]=1
            for (r,c),x in zip(free,vals): M[r,c]=x
            res.append((M@A)%p)
    return res

def orth_in_E(B,dE,p):
    """orthogonal complement within E=first dE coords (standard dot), returned as vectors in E coords"""
    return nullspace(np.array(B)[:, :dE],p,dE)

def pad(x,v):
    y=np.zeros(v,dtype=np.int64); y[:len(x)]=x; return y
