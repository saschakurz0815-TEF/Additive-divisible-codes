"""Proposition prop_qh2_f2: builds the multiset of (h-1)-spaces for the type of the proposition, compares its point multiset with the type
and tests all hyperplane weights for divisibility by q^{h+2}.  Usage: python3 run_f2.py q h"""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from f2 import *
from collections import Counter

def build_f2(q,h,a,b,sp):
    p=q; v=2*h+2
    Bd,Ed,Dd,Fd=h+1,h+2,2*h-1,2*h+1
    mem=[]
    # units of lifted MRD partitions
    for X in mrd(S(v,Ed),[e(v,i) for i in range(Ed,v)],p): mem.append((X,b))
    if a>0:
        for X in mrd(S(v,Bd),[e(v,i) for i in range(Bd,Fd)],p): mem.append((X,a*q))
    c1=(q-1-a)*(q-1)*q
    if c1>0:
        for X in all_subspaces_dim(sp,S(v,Bd),h): mem.append((X,c1))
    dE=Ed
    Ecoords=[e(dE,i) for i in range(dE)]
    pvec=e(dE,h+1)   # B^perp in E
    if h==4:
        # plane spread of E=F_q^6 = F_{q^3}^2
        mats=field_mats(p,3)
        spread=[]
        for M in mats:
            spread.append(np.array([np.concatenate([e(3,k),(M@e(3,k))%p]) for k in range(3)]))
        spread.append(np.array([np.concatenate([np.zeros(3,dtype=np.int64),e(3,k)]) for k in range(3)]))
        inB=[T for T in spread if np.all(T[:,h+1]%p==0)]
        assert len(inB)==1
        T0=inB[0]
        # check every hyperplane of E contains exactly one
        spE=Space(p,6)
        for y in spE.P:
            assert sum(np.all((T@y)%p==0) for T in spread)==1
        for T in spread:
            if np.array_equal(T,T0): continue
            Tv=[pad(t,v) for t in T]
            comp=complement(Tv,S(v,Ed),p)
            W=[e(v,Ed)]  # D = E + e_7
            for X in mrd(comp,W,p,Sa=Tv): mem.append((X,2))
        rho=nullspace(T0,p,dE)  # T0^perp in E
        assert rank(rho,p)==3 and rank(list(rho)+[pvec],p)==3
    else:
        rho=[pvec,e(dE,0),e(dE,1)]
    rho=[np.array(x)%p for x in rho]
    # lines of rho
    lines_rho=all_subspaces_dim(sp,[pad(x,v) for x in rho],2)
    lines_rho=[L[:, :dE] for L in lines_rho]
    Lmult=[]
    if h==3:
        kappa=2*q*q+(q*q-1)*(q-b); y=q*q+(q-1)*(q-b); z=q+(q-1)*(q-b)
        comp=complement(rho,Ecoords,p)
        for X in mrd(rho,comp,p): Lmult.append((X,kappa))
        for L in lines_rho:
            through=rank(list(L)+[pvec],p)==2
            Lmult.append((L,y if through else z))
    else:
        # line spread of E=F_{q^2}^3
        mats=field_mats(p,2)
        reps=[]
        for A_ in mats:
            for B_ in mats: reps.append((np.eye(2,dtype=np.int64),A_,B_))
        Z=np.zeros((2,2),dtype=np.int64); I=np.eye(2,dtype=np.int64)
        for A_ in mats: reps.append((Z,I,A_))
        reps.append((Z,Z,I))
        cnt=(q*q-1)*(q-b)
        for (M1,M2,M3) in reps:
            Lb=np.array([np.concatenate([M1@e(2,k),M2@e(2,k),M3@e(2,k)])%p for k in range(2)])
            if cnt>0: Lmult.append((Lb,cnt))
        for L in lines_rho:
            through=rank(list(L)+[pvec],p)==2
            Lmult.append((L,q*q if through else q))
    for L,mu in Lmult:
        Xp=nullspace(L,p,dE)
        mem.append((np.array([pad(x,v) for x in Xp]),mu))
    return mem

def target_f2(q,h,a,b,sp):
    v=2*h+2
    return b*sp.chi(S(v,v))+a*q*sp.chi(S(v,2*h+1))+(q-b)*q**h*sp.chi(S(v,h+2))+(q-1-a)*q**(h+1)*sp.chi(S(v,h+1))+2*q**3*sp.chi(S(v,2*h-1))

if __name__=="__main__":
    q,h=int(sys.argv[1]),int(sys.argv[2])
    sp=Space(q,2*h+2)
    for a in range(q):
        for b in range(1,q):
            mem=build_f2(q,h,a,b,sp)
            n=sum(m for _,m in mem)
            pm=pointmult(sp,mem)
            ok=np.array_equal(pm,target_f2(q,h,a,b,sp))
            cnt=weights(sp,mem,h)
            w=n-cnt
            dist=Counter(w.tolist())
            div=all(x%(q**(h+2))==0 for x in dist)
            pred=2*q**(h+3)+q**(h+2)+2*q**3+a*q+b
            print(q,h,a,b,"n",n,n==pred,"type",ok,"div",div,sorted((k//q**(h+2),c) for k,c in dist.items()))
