# Exact bookkeeping check of Lemma lemma_cone_family (units (1)-(6) add up to the type T_j) for random parameters, j in 1..5, q in {2,3,4,5,7}.
# Usage: python3 cone_bookkeeping.py
import random
from collections import defaultdict
def br(n,q): return (q**n-1)//(q-1) if n>0 else 0
def build(q,h,j,g,c,lam,s,t,p):
    # returns (multiset over chi_{S_i}, list of copy counts) following steps (1)-(6)
    M=defaultdict(int); cnt=[]
    A,B,E,D,F=h-1,h+1,h+2,2*h-1,2*h+1
    rho=[sum(c[i]*q**i for i in range(k+1)) for k in range(j)]
    def add(d,mult):
        for k,v in d.items(): M[k]+=mult*v
    def cone(m): return {m:1, A:q*br(m-h,q)}  # each (h-1)-space of S_m through A, all of them
    def Dset(i): return {i:1, i-1:-1, A:q**(i-h)}
    for k in range(j):
        add({2*h+j-k:1, h+j-k:-1}, lam[k])
        n=c[k]*q**k-lam[k]-(s if k==j-1 else 0); cnt.append(n); add(cone(2*h+j-k), n)
    add({F:1, A:q**(h+1)}, s)
    add({D:q*q, B:br(h,q)+q}, t)
    n=g*q**(j+1)-t*q*q; cnt.append(n); add(cone(D), n)
    U=[q**h*(q**(k+1)-rho[k])+sum(lam[:k+1]) for k in range(j-1)]
    for k in range(j-2):
        add(Dset(h+j-k), U[k]); cnt.append(U[k])
    if j>=2:
        n=U[j-2]-p*q**(h-1); cnt.append(n); add(Dset(h+2), n)
    else:
        assert p==0
    add({E:q**(h-1), B:q*br(h-2,q)}, p)
    rh=rho[-1]
    y4=rh+g*q**(j+1)-sum(q**(j-k)*lam[k] for k in range(j))-s-(q+1)*t-q*p
    y3=q**h*(q**j-rh)+sum(lam)-(br(h,q)+q)*t-(br(h,q)-1)*p-br(h,q)*y4
    add({B:1, A:q}, y3); add({B:br(h,q)}, y4)
    return {k:v for k,v in M.items() if v}, cnt, y3, y4
def target(q,h,j,g,c):
    T=defaultdict(int)
    for k in range(j): T[2*h+j-k]+=c[k]*q**k
    T[h+j]+=(q-c[0])*q**h
    for k in range(1,j): T[h+j-k]+=(q-1-c[k])*q**(h+k)
    T[2*h-1]+=g*q**(j+1); T[h-1]+=(j-g)*q**(h+j+1)
    return {k:v for k,v in T.items() if v}
random.seed(1); bad=0; tested=0
for _ in range(20000):
    q=random.choice([2,3,4,5,7]); j=random.randint(1,5); h=random.randint(3,9); g=random.randint(0,j)
    c=[random.randint(1,q-1)]+[random.randint(0,q-1) for _ in range(j-1)]
    rho=[sum(c[i]*q**i for i in range(k+1)) for k in range(j)]
    lam=[random.randint(0,c[k]*q**k) for k in range(j)]
    s=random.randint(0,c[j-1]*q**(j-1)-lam[j-1])
    t=random.randint(0,g*q**(j-1))
    p=random.randint(0,q*(q**(j-1)-(rho[j-2] if j>=2 else 0))) if j>=2 else 0
    M,cnt,y3,y4=build(q,h,j,g,c,lam,s,t,p)
    tested+=1
    if M!=target(q,h,j,g,c) or min(cnt)<0: bad+=1; print("BAD",q,h,j,g,c,lam,s,t,p,M,target(q,h,j,g,c),cnt); break
    # cardinality
    rh=rho[-1]; card=sum(v*br(k,q) for k,v in target(q,h,j,g,c).items())
    assert card==br(h,q)*((j*q+1)*q**(h+j)+rh+g*q**(j+1))
    # divisibility of type coefficients
    for k,v in target(q,h,j,g,c).items(): assert v%q**(2*h+j-k)==0
print("tested",tested,"bad",bad)
