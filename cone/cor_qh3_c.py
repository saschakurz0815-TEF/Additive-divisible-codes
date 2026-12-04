"""Parameters of Corollary cor_qh3(c): Lemma lemma_cone_family with j=3 and
y_B, y_AB >= 0 (exact integers).  y_AB = [h]_q Z + W with
 Z=(q-1)(q^3-rho)-y_B-tau-nu,  W=q^3-rho+mu0+mu1+mu2+nu-q*tau.
g=1: explicit parameters of the proof (all h>=3), checked for h in {3,4} and all prime powers q<=31, 1<=c<=q-1, 0<=d,e<=q-1.
g=2: search (integer program) over mu_0,mu_1,mu_2,sigma,tau,nu with y_B>=0, Z>=1, [4]_q Z+W>=0 (then y_AB>=0 for all h>=4),
     for q in {3,4,5,7,8,9} and all (c,d,e) except (q,c,d,e)=(3,1,0,1) and e=q-1 with c<=2.
Usage: python3 cor_qh3_c.py
"""
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
br=lambda q,n:(q**n-1)//(q-1)

def check_g1(q,h,c,d,e):
    rho=c+d*q+e*q*q; g=1
    T=q**3-c*q*q+e*q+d-c
    mu0=c; tau=c; sg=0
    mu2=min(e*q*q,T); mu1=min(d*q,(T-mu2)//q); nu=T-mu2-q*mu1
    mus=[mu0,mu1,mu2]
    if min(mus+[nu,tau,T])<0: return False
    if mu0>c or mu1>d*q or mu2>e*q*q or tau>g*q**2 or nu>q*((e+1)*q**2-rho): return False
    yB=rho+g*q**4-sum(q**(3-k)*mus[k] for k in range(3))-sg-(q+1)*tau-q*nu
    H=br(q,h)
    yAB=q**h*(q**3-rho)+sum(mus)-(H+q)*tau-(H-1)*nu-H*yB
    return yB>=0 and yAB>=0

def find_g2(q,c,d,e):
    rho=c+d*q+e*q*q; g=2
    # variables: mu0,mu1,mu2,sigma,tau,nu
    lo=np.zeros(6); hi=np.array([c,d*q,e*q*q,e*q*q,g*q*q,q*((e+1)*q*q-rho)],dtype=float)
    # mu2+sigma <= e q^2
    cons=[]
    A=np.zeros((1,6)); A[0,2]=1; A[0,3]=1; cons.append(LinearConstraint(A,-np.inf,e*q*q))
    # y_B = rho+g q^4 - q^3 mu0 - q^2 mu1 - q mu2 - sigma - (q+1)tau - q nu >= 0
    yb=np.array([-q**3,-q**2,-q,-1,-(q+1),-q],dtype=float); yb0=rho+g*q**4
    cons.append(LinearConstraint(yb.reshape(1,6),-yb0,np.inf))
    # Z = (q-1)(q^3-rho) - y_B - tau - nu >= 1
    Z=-yb+np.array([0,0,0,0,-1,-1],dtype=float); Z0=(q-1)*(q**3-rho)-yb0
    cons.append(LinearConstraint(Z.reshape(1,6),1-Z0,np.inf))
    # [4]Z+W >= 0, W = q^3-rho+mu0+mu1+mu2+nu-q tau
    W=np.array([1,1,1,0,-q,1],dtype=float); W0=q**3-rho
    F=br(q,4)*Z+W; F0=br(q,4)*Z0+W0
    cons.append(LinearConstraint(F.reshape(1,6),-F0,np.inf))
    r=milp(np.zeros(6),constraints=cons,integrality=np.ones(6),bounds=Bounds(lo,hi))
    if r.status!=0: return None
    x=[int(round(v)) for v in r.x]
    mu0,mu1,mu2,sg,tau,nu=x
    # exact verification
    assert 0<=mu0<=c and 0<=mu1<=d*q and mu2>=0 and sg>=0 and mu2+sg<=e*q*q and 0<=tau<=g*q*q and 0<=nu<=q*((e+1)*q*q-rho)
    yB=rho+g*q**4-q**3*mu0-q*q*mu1-q*mu2-sg-(q+1)*tau-q*nu
    Zv=(q-1)*(q**3-rho)-yB-tau-nu; Wv=q**3-rho+mu0+mu1+mu2+nu-q*tau
    assert yB>=0 and Zv>=1 and br(q,4)*Zv+Wv>=0
    return x

if __name__=='__main__':
    PP=[2,3,4,5,7,8,9,11,13,16,17,19,23,25,27,29,31]
    bad=0; n=0
    for q in PP:
        for h in (3,4):
            for c in range(1,q):
                for d in range(q):
                    for e in range(q):
                        n+=1
                        if not check_g1(q,h,c,d,e): bad+=1; print('g=1 FAIL',(q,h,c,d,e))
    print('g=1: %d parameter tuples (q,h,c,d,e), failures: %d'%(n,bad))
    n=0; bad=0; skipped=[]
    for q in (3,4,5,7,8,9):
        for c in range(1,q):
            for d in range(q):
                for e in range(q):
                    stated=((q,c,d,e)!=(3,1,0,1)) and (e<=q-2 or c>=3)
                    x=find_g2(q,c,d,e)
                    if stated:
                        n+=1
                        if x is None: bad+=1; print('g=2 NO SOLUTION',(q,c,d,e))
                    elif x is not None: skipped.append((q,c,d,e))
    print('g=2: %d stated tuples (q,c,d,e), without solution: %d'%(n,bad))
    print('g=2: excluded tuples for which the search nevertheless finds parameters:',skipped)
