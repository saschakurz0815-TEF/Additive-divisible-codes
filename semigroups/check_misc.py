"""Further semigroup statements: Equation (eq_N_243) (minimal generators for (q,h,Delta)=(3,3,243),(3,2,243)),
Frobenius number 23 of <6,7,15> versus F_{2,2,1}=29 (Remark after Theorem thm_finite_exceptions),
Equation (eq_apery_qhj) for (q,h,j)=(5,5,3)."""
import time
from necessary_conditions import Aprime_apery, mingens
from apery_formula_lib import apery, formula

N243_33=[243,252,757,975,978,1002,1003,1005,1006,1702,1703,1705,1706,1708,1709,1730,1733,1736]
N243_32=[243,270,273,820,981,982,990,991,992,1000,1001,1071,1072,1073,1081,1082,1091,1704,1707,1713,1714,
         1716,1717,1722,1723,1724,1725,1726,1727]
for (q,h,D,exp) in [(3,3,243,N243_33),(3,2,243,N243_32)]:
    g=mingens(Aprime_apery(q,h,D),D)
    print('(q,h,Delta)=(%d,%d,%d): %d generators, equal to eq_N_243: %s'%(q,h,D,len(g),g==sorted(exp)),flush=True)

def frobenius(gens):
    M=max(gens); ok=[True]+[False]*(20*M)
    for n in range(1,len(ok)): ok[n]=any(n>=g and ok[n-g] for g in gens)
    return max(n for n in range(len(ok)) if not ok[n])
print('Frobenius number of <6,7,15>:',frobenius([6,7,15]))
q,h,l=2,2,1; Hq=(q**h-1)//(q-1)
print('F_{2,2,1} =', q**(l-1)*(q*q*Hq*Hq-q*Hq-1))

t=time.time(); q,h,j=5,5,3; l=h+j; ap=apery(q,h,l)
print('(q,h,j)=(5,5,3): formula mismatches', sum(ap[r]!=formula(q,h,j,r) for r in range(1,q**l)), '[%.1fs]'%(time.time()-t))
