"""Library: exact integer computation of the semigroup A_q^{Delta,h} of necessary conditions
(Lemmas exclusion, counting, moment, Theorem digit sum) by its Apery set.
Aprime_apery(q,h,Delta) returns ap[rho] = smallest n = rho mod Delta satisfying all conditions (ap[0]=0),
mingens(ap,Delta) the minimal generators of the semigroup {n: n>=ap[n mod Delta]}."""

def factor_p(q):
    for p in range(2,q+1):
        if q%p==0:
            e=0; x=q
            while x%p==0: x//=p; e+=1
            assert x==1
            return p,e

def qint(i,q): return (q**i-1)//(q-1)

def point_gens(q,c):
    """generators of lengths of p^c-divisible multisets of points over F_q"""
    p,e=factor_p(q)
    if c==0: return [1]
    a=-(-c//e); b=a*e-c
    g=[qint(a+1,q)]+[p**(i*e-b)*qint(a+1-i,q) for i in range(1,a+1)]
    return g

def semigroup_member_table(gens,N):
    ok=bytearray(N+1); ok[0]=1
    for n in range(1,N+1):
        for g in gens:
            if g<=n and ok[n-g]: ok[n]=1; break
    return ok

def sigma(x,q):
    s=0
    while x: s+=x%q; x//=q
    return s

def is_qint(x,q):
    v=1
    while True:
        if qint(v,q)==x: return True
        if qint(v,q)>x: return False
        v+=1

def Aprime_apery(q,h,Delta,use_digit=True,use_moment=True,N=None):
    p,e=factor_p(q)
    a=0; m=Delta
    while m%p==0: m//=p; a+=1
    H=qint(h,q)
    assert H%m==0
    t=H//m
    if N is None: N=(Delta+1)*q**h*4+10*Delta
    pg=point_gens(q,a+(h-1)*e)
    L=semigroup_member_table(pg,H*N//m+1)
    ap=[None]*Delta
    for n in range(1,N+1):
        rho=n%Delta
        if ap[rho] is not None: continue
        if (H*n)%m: continue
        if not L[H*n//m]: continue
        if rho:
            if n< rho*q**h+m: continue
            if use_moment and n==rho*q**h+m and not is_qint(H*n//m,q): continue
            s=(n-rho*q**h)//m
            if use_digit and sigma(s+(q-1)*rho*t,q)>s: continue
        ap[rho]=n
    ap[0]=0
    assert all(x is not None for x in ap), (q,h,Delta)
    return ap

def mingens(ap,Delta):
    S=lambda n: n>=ap[n%Delta]
    gens=[Delta]
    for r in range(1,Delta):
        w=ap[r]
        dec=False
        for r2 in range(1,Delta):
            w2=ap[r2]
            if w2<w and S(w-w2): dec=True;break
        if not dec: gens.append(w)
    return sorted(gens)
