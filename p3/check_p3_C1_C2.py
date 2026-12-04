"""Inequalities (eq_p3_C1) and (eq_p3_C2) of Appendix app_p3 for r in {3,4}, exact rational arithmetic.
(C1) for all digit-good patterns of level r with c_0=2, (C2) for those with c_0=c_2=2.
Expected: C1 holds for all of them, C2 fails only for r=4 and (c_0,...,c_4)=(2,0,2,0,2)."""
from fractions import Fraction as Fr
from itertools import product
def qint(k): return (3**k-1)//2
fails_C1=[]; fails_C2=[]; cnt1=cnt2=0
for r in (3,4):
    s=[3**i*qint(r+1-i) for i in range(r+1)]
    for c in product(range(3),repeat=r+1):
        if not all(c[i]+c[i+1]<=2 for i in range(r)) or c[0]!=2: continue
        N=sum(ci*3**i for i,ci in enumerate(c)); n=sum(ci*si for ci,si in zip(c,s))
        cnt1+=1
        if not (3*qint(r)+Fr(2*n-2,3**(r+1)-N-2) < 2*3**r): fails_C1.append((r,c))
        if c[2]==2:
            cnt2+=1
            N2=Fr(N+1,3); n2=Fr(n-1-s[0],3)
            lhs=(2*3**(r-1)-3*qint(r-1))*(3**r-N2)-2*3**(r-1)+qint(r-1)
            if not lhs>=2*n2: fails_C2.append((r,c))
print('patterns with c_0=2 (r=3,4):',cnt1,' with c_0=c_2=2:',cnt2)
print('failures of (eq_p3_C1):',fails_C1)
print('failures of (eq_p3_C2):',fails_C2)
assert fails_C1==[] and fails_C2==[(4,(2,0,2,0,2))]
print('as stated in the paper')
