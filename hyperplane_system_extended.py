"""Remark rem_hyperplane_system: the hyperplane system for type 3^a 2^b 1^c extended by the counts of triples and 4-subsets
of points and by the variable lam for the number of lines (all unknowns non-negative, exact rational arithmetic).
Usage: python3 hyperplane_system_extended.py a b c vmin vmax [integer]
For every v in vmin..vmax the output is LP-feasible or EXCLUDED (Farkas certificate verified).  With the option integer the system is
decided over the non-negative integers by exact branch and bound (the output is integer-feasible or integer-infeasible); one value of v
can take several minutes.  Example: python3 hyperplane_system_extended.py 1 0 43 7 60 shows EXCLUDED for every v."""
import sys
from lib import hyperplane_system_exact as H
from fractions import Fraction as Fr
from math import comb
def ext(a,b,c,v):
    n=7*a+3*b+c
    kinds,cols,rhs=H.system(a,b,c,v)
    cols=[col[:] for col in cols]; rhs=rhs[:]
    for (p,l,r),col in zip(kinds,cols):
        i=7*p+3*(a-p)+3*l+(b-l)+r
        col+= [Fr(comb(i,3)),Fr(comb(i,4)),Fr(0)]
    # rows: the 10 old equations, the counts of triples (S3) and 4-subsets (S4), and the equation lam - s = 7a+b with a slack s
    zero=[Fr(0)]*10
    lam=zero+[Fr(-(2**(v-3))) if v>=3 else Fr(0), Fr(-(2**(v-4))*(n-3)) if v>=4 else Fr(0), Fr(-1)]
    mu =zero+[Fr(0),Fr(-(2**(v-4))) ,Fr(0)]
    slack=zero+[Fr(0),Fr(0),Fr(1)]
    lam[12]=Fr(1); slack[12]=Fr(-1)
    cols+= [lam,mu,slack]
    rhs+= [Fr(comb(n,3))*(Fr(2)**(v-3)-1), Fr(comb(n,4))*(Fr(2)**(v-4)-1), Fr(7*a+b)]
    return kinds,cols,rhs
if __name__=="__main__":
    a,b,c,vmin,vmax=map(int,sys.argv[1:6]); integer=len(sys.argv)>6 and sys.argv[6]=="integer"
    for v in range(vmin,vmax+1):
        kinds,cols,rhs=ext(a,b,c,v)
        if integer:
            print(v,'integer-feasible' if H.integer_feasible(cols,rhs,limit=10**6) else 'integer-infeasible',flush=True)
        else:
            feas,y=H.farkas(cols,rhs)
            if not feas: assert H.verify(cols,rhs,y)
            print(v,'LP-feasible' if feas else 'EXCLUDED',flush=True)
