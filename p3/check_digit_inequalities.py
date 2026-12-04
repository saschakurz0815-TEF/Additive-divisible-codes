"""Exact checks for Appendix app_p3 and app_p2: identities for digit-good patterns, (eq_p3_dagger) for p in {2,3} and small r
(17 digit-good patterns with c_0>=1 for p=3, r=3, maximum 266/23 < 15), and further inequalities of these appendices.
Usage: python3 check_digit_inequalities.py"""
import math
from fractions import Fraction as Fr
from itertools import product

def qint(k,p): return (p**k-1)//(p-1)

def patterns(r,p):
    for c in product(range(p),repeat=r+1):
        if all(c[i]+c[i+1]<=p-1 for i in range(r)):
            yield c

def NC(c,p): return sum(ci*p**i for i,ci in enumerate(c)), sum(c)

def Q(c,p,r):
    N,C=NC(c,p); return Fr(p**(r+1)*C-N, p**(r+1)-N)

def maxQ_dp(r,p,c0set):
    # max Q over digit-good patterns of level r with c_0 in c0set.
    # For fixed C, Q is non-decreasing in N, so keep max N for (last digit, C).
    st={}
    for c0 in c0set: st[(c0,c0)]=max(st.get((c0,c0),-1),c0)
    for i in range(1,r+1):
        nst={}
        for (last,C),N in st.items():
            for d in range(p-last):
                key=(d,C+d); val=N+d*p**i
                if nst.get(key,-1)<val: nst[key]=val
        st=nst
    best=None
    for (last,C),N in st.items():
        if C==0: continue
        q=Fr(p**(r+1)*C-N,p**(r+1)-N)
        if best is None or q>best: best=q
    return best

ok=True
# 0) identities and the bound on N, C, digits uniqueness (small r brute force)
for p in (2,3):
    for r in range(0,9 if p==2 else 6):
        for c in patterns(r,p):
            N,C=NC(c,p)
            n=sum(ci*p**i*qint(r+1-i,p) for i,ci in enumerate(c))
            assert (p-1)*n==p**(r+1)*C-N
            assert Fr(N)<=Fr(p**(r+2),p+1)
            assert C<=(p-1)*((r+2)//2)
            if c[0]==0: assert C<=(p-1)*((r+1)//2)
print("identities, N <= p^{r+2}/(p+1), C bounds: ok")

# 0b) uniqueness of digits: brute force small r
for p in (2,3):
    for r in range(1,6 if p==2 else 4):
        s=[p**i*qint(r+1-i,p) for i in range(r+1)]
        good={}
        for c in product(range(p),repeat=r+1):
            n=sum(a*b for a,b in zip(c,s)); good[n]=c
        # all representations with e_i>=0
        nmax=max(good)
        cnt={}
        def gen(i,rem,e):
            if i==len(s):
                n=nmax-rem
                cnt.setdefault(n,[]).append(tuple(e)); return
            for k in range(rem//s[i]+1):
                gen(i+1,rem-k*s[i],e+[k])
        gen(0,nmax,[])
        for n,c in good.items():
            assert cnt[n]==[c],(p,r,n,cnt[n],c)
print("digits unique: ok")

# 1) divisibility lemma: c0=0, Q < [r+1]_p + 1
R2,R3=200,120
for p,R in ((2,R2),(3,R3)):
    for r in range(1,R+1):
        m=maxQ_dp(r,p,[0])
        if not m < qint(r+1,p)+1: ok=False; print("div fails",p,r,m)
        # general estimate: (p^2-1)(r+1)/2 < [r+1]+1 for p=2 r>=1, p=3 r>=2
        est=Fr((p*p-1)*(r+1),2)
        if (p==2 or r>=2) and not est< qint(r+1,p)+1: ok=False; print("div est fails",p,r)
        if r<=12 and p==2 or r<=7:
            mm=max((Q(c,p,r) for c in patterns(r,p) if c[0]==0 and sum(c)>0))
            assert mm==m,(p,r,mm,m)
print("div lemma inequality: ok" if ok else "FAIL")
print(" p=3,r=1 direct values:",[Q(c,3,1) for c in patterns(1,3) if c[0]==0 and sum(c)>0])
print(" p=2 r=2 pattern (0,1,1):",Fr(8*2-6,8-6),"<",qint(3,2)+1)

# 2) dagger: Q < (p^r+p-1)/(p-1) for c0>=1  (p=2: r>=1, p=3: r>=3)
for p,R,rmin in ((2,R2,1),(3,R3,3)):
    for r in range(rmin,R+1):
        m=maxQ_dp(r,p,range(1,p))
        thr=Fr(p**r+2*p-3,p-1)
        if not m<thr: ok=False; print("dagger fails",p,r,m,thr)
        # consequence: (p-1)#R+1 < (p+1)p^r whenever #R <= p[r]+Q
        Rmax=(p*qint(r,p)*1)+m
        Rint=math.floor(Rmax)
        assert Rmax < Fr((p+1)*p**r+p-3,p-1)
        if not (p-1)*Rint+1<(p+1)*p**r: ok=False; print("weight fails",p,r)
        est=(p+1)*(p-1)*((r+2)//2)
        if (p==2 and r>=3 or p==3 and r>=4) and not est<thr: ok=False; print("dagger est fails",p,r)
        if (p==2 and r<=12) or r<=7:
            mm=max((Q(c,p,r) for c in patterns(r,p) if c[0]>=1))
            assert mm==m
    print(" p=%d small r max Q:"%p,[(r,maxQ_dp(r,p,range(1,p)),Fr(p**r+2*p-3,p-1)) for r in range(rmin,rmin+3)])
# p=3 failure of dagger for r=1,2 (as in the paper's remark)
for r in (1,2):
    print(" p=3 r=%d:"%r,[(c,Q(c,3,r)) for c in patterns(r,3) if c[0]>=1 and not Q(c,3,r)<Fr(3**r+3,2)])
print(" p=3 r=3 #patterns c0>=1:",sum(1 for c in patterns(3,3) if c[0]>=1), "max",maxQ_dp(3,3,[1,2]))
print("ALL OK" if ok else "SOME FAIL")
