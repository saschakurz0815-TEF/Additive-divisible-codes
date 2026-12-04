"""Corollary cor_qh3 (a) (qh2) and (c) (qh3): builds explicit instances and tests the hyperplane weights.  Usage: python3 run_qh.py qh2|qh3 q h"""
import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from f2 import *
from collections import Counter

def through_A(sp,A,amb,v):
    """(h-1)-spaces X with A<=X<=span(amb), dim X=dim A+1"""
    p=sp.p; comp=complement(A,amb,p)
    out=[]
    for c in sp.coeffs(len(comp)):
        x=sum(int(ci)*comp[i] for i,ci in enumerate(c))%p
        out.append(np.array(list(A)+[x]))
    return out
def through_A_notin(sp,A,amb,small,v):
    return [X for X in through_A(sp,A,amb,v) if rank(list(small)+[X[-1]],sp.p)>len(small)]

def build_qh2(q,h,a,b,sp):
    p=q; v=2*h+2
    A=S(v,h-1); B=S(v,h+1); E=S(v,h+2); F=S(v,2*h+1); V=S(v,v)
    z=(q-1-a)*q**(h+1)+(q-b)*q**h-b*qb(h,q)+a
    assert z>=1
    mem=[(X,b) for X in through_A(sp,A,V,v)]
    if a: mem+=[(X,a*(q-1)) for X in through_A(sp,A,F,v)]
    if a: mem+=[(X,a) for X in mrd(B,[e(v,i) for i in range(h+1,2*h+1)],p)]
    mem+=[(X,(q-b)*q**h) for X in through_A_notin(sp,A,E,B,v)]
    mem+=[(X,z) for X in through_A(sp,A,B,v)]
    mem+=[(X,b) for X in all_subspaces_dim(sp,B,h)]
    tgt=b*sp.chi(V)+a*q*sp.chi(F)+(q-b)*q**h*sp.chi(E)+(q-1-a)*q**(h+1)*sp.chi(B)+2*q**(h+3)*sp.chi(A)
    return mem,tgt,2*q**(h+3)+q**(h+2)+a*q+b,h+2

def build_qh3(q,h,c,e_,sp,GinF=True):
    p=q; v=2*h+3
    A=S(v,h-1); B=S(v,h+1); E=S(v,h+2); G=S(v,h+3); V=S(v,v)
    if GinF: F=S(v,2*h+1)
    else:  # F contains B but not G (when possible)
        F=S(v,h+1)+[e(v,i) for i in range(h+3,h+3+h)]
    y=(q-1)*q**(h+1)+(q-c)*q**h
    z=(q-1-e_)*q**(h+2)+e_*q+y-c*qb(h,q)
    assert z>=1
    mem=[(X,c) for X in through_A(sp,A,V,v)]
    if e_: mem+=[(X,e_*(q-1)*q) for X in through_A(sp,A,F,v)]
    if e_:
        comp=complement(B,F,p)
        mem+=[(X,e_*q) for X in mrd(B,comp,p)]
    mem+=[(X,(q-c)*q**h) for X in through_A_notin(sp,A,G,E,v)]
    mem+=[(X,y) for X in through_A_notin(sp,A,E,B,v)]
    mem+=[(X,z) for X in through_A(sp,A,B,v)]
    mem+=[(X,c) for X in all_subspaces_dim(sp,B,h)]
    tgt=c*sp.chi(V)+e_*q*q*sp.chi(F)+(q-c)*q**h*sp.chi(G)+(q-1)*q**(h+1)*sp.chi(E)+(q-1-e_)*q**(h+2)*sp.chi(B)+3*q**(h+4)*sp.chi(A)
    return mem,tgt,(3*q+1)*q**(h+3)+c+e_*q*q,h+3

def check(sp,mem,tgt,pred,h,ex,q,label):
    n=sum(m for _,m in mem); pm=pointmult(sp,mem)
    cnt=weights(sp,mem,h); w=n-cnt; dist=Counter(w.tolist())
    div=all(x%(q**ex)==0 for x in dist)
    print(label,"n",n,n==pred,"type",np.array_equal(pm,tgt),"div",div,sorted((k//q**ex,c) for k,c in dist.items()))

if __name__=="__main__":
    which,q,h=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
    if which=="qh2":
        sp=Space(q,2*h+2)
        for a in range(q):
            for b in range(1,q):
                mem,tgt,pred,ex=build_qh2(q,h,a,b,sp); check(sp,mem,tgt,pred,h,ex,q,(q,h,a,b))
    else:
        sp=Space(q,2*h+3)
        for c in range(1,q):
            for e_ in range(q):
                for g in ([True,False] if h>=3 else [True]):
                    mem,tgt,pred,ex=build_qh3(q,h,c,e_,sp,g); check(sp,mem,tgt,pred,h,ex,q,(q,h,c,e_,"GinF" if g else "G!<F"))
