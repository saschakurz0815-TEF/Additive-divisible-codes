"""Proposition prop_qh2_packing (q=2, h=5): finds the configuration of the packing by an integer linear program and verifies it exactly.
Usage: python3 run_pack.py q h b"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f2 import *
from collections import Counter
from run_f2 import target_f2
from scipy.optimize import milp, LinearConstraint, Bounds

def find_config(q,h,b,spB):
    p=q; d=h+1
    kappa=2*q*q+(q*q-1)*(q-b); beta=(q-b)*q**h+b
    amb=[e(d,i) for i in range(d)]
    Ws=all_subspaces_dim(spB,amb,h-1)
    pis=all_subspaces_dim(spB,amb,3)
    Ls=all_subspaces_dim(spB,amb,2)
    npt=len(spB.P)
    cols=[];kind=[]
    for W in Ws:
        c=np.zeros(npt); c[spB.points_of(W)]=q; cols.append(c); kind.append(('W',W))
    for pi in pis:
        pts=spB.points_of(pi)
        for P in pts:
            c=np.zeros(npt); c[pts]=1; c[P]=0; cols.append(c); kind.append(('pi',pi,P))
    for L in Ls:
        c=np.zeros(npt); c[spB.points_of(L)]=q; cols.append(c); kind.append(('L',L))
    Aell=np.array(cols).T
    nv=len(cols)
    isW=np.array([k[0]=='W' for k in kind],float); isU=1-isW
    cons=[LinearConstraint(Aell,-np.inf,kappa),LinearConstraint(isW[None,:],2*q**3,2*q**3),LinearConstraint(isU[None,:],beta,beta)]
    res=milp(c=np.zeros(nv),constraints=cons,integrality=np.ones(nv),bounds=Bounds(0,np.inf),options={'time_limit':600})
    print("milp status",res.status)
    assert res.status == 0
    x=np.round(res.x).astype(int)
    conf=[(kind[i],x[i]) for i in range(nv) if x[i]>0]
    ell=Aell@x
    assert ell.max()<=kappa
    return conf,ell

def quad_cosets(spB,pi,P,p,d):
    # L_i: 2-dim subspaces of pi not containing P; find b_i with cosets b_i+L_i^perp partitioning B
    Ls=[L for L in all_subspaces_dim(spB,list(pi),2) if rank(list(L)+[spB.P[P]],p)==3]
    assert len(Ls)==p*p
    perps=[nullspace(L,p,d) for L in Ls]
    allv=[np.array(c) for c in itertools.product(range(p),repeat=d)]
    key=lambda x: tuple(np.array(x)%p)
    def coset(bv,K):
        return {key(bv+sum(int(c)*K[i] for i,c in enumerate(cc))) for cc in itertools.product(range(p),repeat=len(K))}
    used=set(); sol=[]
    def bt(i):
        if i==len(Ls): return True
        for bv in allv:
            cs=coset(bv,perps[i])
            if cs & used: continue
            used.update(cs); sol.append(bv)
            if bt(i+1): return True
            used.difference_update(cs); sol.pop()
        return False
    assert bt(0)
    return list(zip(perps,sol))

def build_pack(q,h,a,b,sp,spB,conf,ell):
    p=q; v=2*h+2; d=h+1
    kappa=2*q*q+(q*q-1)*(q-b)
    Bd,Ed,Dd,Fd=h+1,h+2,2*h-1,2*h+1
    mem=[]
    for X in mrd(S(v,Ed),[e(v,i) for i in range(Ed,v)],p): mem.append((X,b))
    if a>0:
        for X in mrd(S(v,Bd),[e(v,i) for i in range(Bd,Fd)],p): mem.append((X,a*q))
    c1=(q-1-a)*(q-1)*q
    if c1>0:
        for X in all_subspaces_dim(sp,S(v,Bd),h): mem.append((X,c1))
    u0=e(v,h+1)
    Bv=S(v,Bd)
    for k,mult in conf:
        if k[0]=='W':
            Wp=[pad(x,v) for x in nullspace(k[1],p,d)]
            comp=complement(Wp,Bv,p)
            for X in mrd(comp,[e(v,i) for i in range(Bd,Dd)],p,Sa=Wp): mem.append((X,mult))
        elif k[0]=='pi':
            for K,bv in quad_cosets(spB,k[1],k[2],p,d):
                X=np.array([pad(x,v) for x in K]+[(u0+pad(bv,v))%p]); mem.append((X,mult))
        else:
            K=[pad(x,v) for x in nullspace(k[1],p,d)]
            Wk=complement(K,Bv,p)
            for c in itertools.product(range(p),repeat=2):
                w=sum(int(ci)*Wk[i] for i,ci in enumerate(c))
                mem.append((np.array(K+[(u0+w)%p]),mult))
    # step 4': hyperplanes H of B, H^perp = point x of B^*
    for i,x in enumerate(spB.P):
        m=kappa-ell[i]
        if m>0:
            H=[pad(y,v) for y in nullspace([x],p,d)]
            mem.append((np.array(H),int(m)))
    return mem

if __name__=="__main__":
    q,h,b=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    spB=Space(q,h+1)
    conf,ell=find_config(q,h,b,spB)
    print("config sizes",Counter(k[0] for k,m in conf for _ in range(m)), "max ell",ell.max())
    sp=Space(q,2*h+2)
    for a in range(q):
        mem=build_pack(q,h,a,b,sp,spB,conf,ell)
        n=sum(m for _,m in mem)
        pm=pointmult(sp,mem)
        ok=np.array_equal(pm,target_f2(q,h,a,b,sp))
        cnt=weights(sp,mem,h); w=n-cnt; dist=Counter(w.tolist())
        pred=2*q**(h+3)+q**(h+2)+2*q**3+a*q+b
        print((q,h,a,b),"n",n,n==pred,"type",ok,"div",all(x%q**(h+2)==0 for x in dist),sorted((k//q**(h+2),c) for k,c in dist.items()))
