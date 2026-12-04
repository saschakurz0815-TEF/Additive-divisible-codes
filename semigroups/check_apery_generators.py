"""Apery formula (Theorem thm_apery_qhj), generating sets G_q^{h,j} (Corollary cor_gens_qhj) and Remarks
rem_apery_nonminimal, rem_N_qh3 of the paper: exact integer computation of the Apery set of the semigroup A_q^h(h+j)
(smallest n = rho mod q^l with H*n/q^l a cardinality of a q^{l+h-1}-divisible point multiset, H=[h]_q, l=h+j).
Usage: python3 check_apery_generators.py          (about 1 minute)
"""
import time
from apery_formula_lib import apery, formula, mingens, G

def line(*a): print(*a, flush=True)

line('== Theorem thm_apery_qhj and Corollary cor_gens_qhj: Equation (eq_apery_qhj) and G_q^{h,j} = minimal generators')
for (q,h,j) in [(2,3,1),(2,4,1),(2,4,2),(2,5,2),(2,6,2),(2,7,2),(3,3,1),(3,4,2),(3,5,2),(3,5,3),(3,6,3),(4,4,2),(4,5,2),(4,5,3),(5,4,2)]:
    t=time.time(); l=h+j; m=q**l
    ap=apery(q,h,l)
    mism=sum(ap[r]!=formula(q,h,j,r) for r in range(1,m))
    if m<=70000:
        g=set(mingens(ap,m)); GG=G(q,h,j)
        n_formula=3+(q-1)*sum((t_+1)*q**(t_-1) for t_ in range(1,j+1))
        line('(q,h,j)=(%d,%d,%d): formula mismatches %d; |G|=%d (stated count %d); minimal generators %d; G minus generators %s; generators minus G %s  [%.1fs]'
             % (q,h,j,mism,len(GG),n_formula,len(g),sorted(GG-g),sorted(g-GG),time.time()-t))
    else:
        line('(q,h,j)=(%d,%d,%d): formula mismatches %d  [%.1fs]' % (q,h,j,mism,time.time()-t))

line('== Remark rem_N_qh3: q=2, j=3, 6<=h<=8: 19 generators of the stated form')
for h in (6,7,8):
    l=h+3; m=2**l; D=2**(h+3)
    exp={D,D+8,2**(2*h)+2**h+1,3*D+4,3*D+20}
    exp|={5*D+2+4*e+16*g for e in (0,1) for g in (0,1,2)}
    exp|={5*D+1+2*d+4*e+32*g for d in (0,1) for e in (0,1) for g in (0,1)}
    g=set(mingens(apery(2,h,l),m))
    line('h=%d: %d generators, equal to the stated set (%d elements): %s' % (h,len(g),len(exp),g==exp))

line('== Remark rem_apery_nonminimal: j >= q+1: Equation (eq_apery_qhj) fails for 16 residues, (q,j)=(2,3), 5<=h<=15')
for h in range(5,16):
    l=h+3; ap=apery(2,h,l)
    bad=[r for r in range(1,2**l) if ap[r]!=formula(2,h,3,r)]
    line('h=%d: %d residues' % (h,len(bad)))
