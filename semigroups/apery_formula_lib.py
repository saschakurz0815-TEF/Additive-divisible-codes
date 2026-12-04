"""Apery set of A_q^h(l), the formula of Theorem thm_apery_qhj, and the generating set G_q^{h,j} (exact integer arithmetic)."""
def qint(i,q): return (q**i-1)//(q-1)
def inL(x,r,q):
    # q^r-divisible multiset cardinalities: S_q(r,0)-adic, s_i=q^i[r+1-i]
    if x<0: return False
    for i in range(r):
        s=q**i*qint(r+1-i,q)
        c=(x//q**i)%q
        x-=c*s
        if x<0: return False
    s=q**r
    return x%s==0 and x>=0
def apery(q,h,l):
    m=q**l; H=qint(h,q); r=l+h-1
    ap=[0]*m
    for rho in range(1,m):
        k=(rho*(q**h-1))//m+1
        while not inL(H*(rho+k*m),r,q): k+=1
        ap[rho]=rho+k*m
    return ap
def vq(x,q):
    v=0
    while x%q==0: x//=q; v+=1
    return v
def formula(q,h,j,rho):
    l=h+j; kap=(rho*(q**h-1))//q**l+1
    return rho+(kap+q*max(0,j-vq(rho,q)-rho//q**(j+1)))*q**l
def mingens(ap,m):
    inS=lambda x: x>=0 and x>=ap[x%m]
    gens=[m]
    for w in ap[1:]:
        if not any(w2!=w and inS(w-w2) for w2 in ap[1:] if w2<w): gens.append(w)
    return sorted(gens)
def G(q,h,j):
    s={q**(h+j),q**(h+j)+q**j,q**(2*h)+q**h+1}
    for i in range(j):
        for u in range(1,q**(j-i)):
            if u%q==0: continue
            for f in range(j-i+1):
                s.add(((j-i)*q+1)*q**(h+j)+q**i*u+f*q**(j+1))
    return s
