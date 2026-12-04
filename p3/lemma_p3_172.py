"""Exact rational check of the table in the proof of Lemma lemma_p3_172 (p=3): for x=54..58 the polynomial psi, the
constant nu, and the coefficients alpha, beta of the linear form alpha*X+beta, X=3^{w-5}. Prints x, alpha, beta and True flags."""
from fractions import Fraction as F
from math import comb
tab={54:(lambda h:(h-18)*(h-27),F(13,70),27,F(5861,70),F(14823,70),False),
55:(lambda h:(h-19)*(h-28),F(13,90),28,F(182,5),F(971,5),False),
56:(lambda h:(h-20)*(h-29)*(70-h),F(13,6384),29,F(423,76),F(10667,76),True),
57:(lambda h:(h-20)*(h-21)*(63-h),F(13,2800),21,F(1543,350),F(100137,700),True),
58:(lambda h:(h-21)*(h-22)*(66-h),F(13,3816),22,F(2165,53),F(7693,53),True)}
for x,(phi,c,nu,al,be,cub) in tab.items():
    assert F(13,phi(13))==c
    p=lambda t:t-c*phi(t)
    A=list(range(13,x-36+1))+[x-27,x]
    assert p(13)==0 and all(phi(a)>=0 for a in A) and all(p(a)<=a for a in A)
    assert max(p(a) for a in A if a!=13)==nu and nu>=0
    v=[p(F(t)) for t in range(5)]
    d1=[v[i+1]-v[i] for i in range(4)]; d2=[d1[i+1]-d1[i] for i in range(3)]; d3=[d2[1]-d2[0]]; d4=d2[2]-d2[1]
    e0,e1,e2,e3=v[0],d1[0],d2[0],d3[0]; assert d4==d3[0]  # cubic
    assert all(e0+e1*t+e2*comb(t,2)+e3*comb(t,3)==p(F(t)) for t in range(80))
    assert (e3==6*c) if cub else e3==0
    def diff(X):
        B=lambda k: F(3**(5-k)*X-1,2)
        lhs=e0*B(0)+e1*x*B(1)+e2*comb(x,2)*B(2)+e3*comb(x,3)*B(3)
        rhs=5*x*B(1)-172*X*(x-1)+nu*B(5)
        return lhs-rhs
    b=diff(0); a=diff(1)-b
    print(x,a,b,a==al,b==be, all(diff(3**k)==a*3**k+b for k in range(6)))
