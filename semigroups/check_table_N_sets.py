"""Minimal generators of the semigroup of necessary conditions (Lemmas exclusion, counting, moment, Theorem digit sum)
for the parameters (q,h,Delta) of Table table_N_sets, compared with the sets stated in the paper.
Usage: python3 check_table_N_sets.py
Output: one line per parameter triple, 'ok' if the computed minimal generators equal the stated set."""
import sys, time
from necessary_conditions import Aprime_apery, mingens

EXPECTED = {
 (2,2,8):[8,10,21,25], (2,2,16):[16,20,21,50],
 (2,3,16):[16,18,49,53,73], (2,3,32):[32,36,73,98,106,107,161,163],
 (2,3,64):[64,72,73,196,212,214,321,322,323,325,326,327],
 (2,4,64):[64,68,194,202,273,321,323,329,331,339],
 (2,5,128):[128,132,386,394,641,643,649,651,657,659,1057],
 (2,4,32):[32,34,97,101,273], (2,5,64):[64,66,193,197,1057],
 (3,2,27):[27,30,91,109,110,119], (3,2,81):[81,90,91,327,330,357,568,569,571,572,574,575],
 (3,3,81):[81,84,325,326,334,335,757], (3,4,243):[243,246,973,974,982,983,6643],
 (3,4,729):[729,738,2919,2922,2946,2949,5104,5105,5107,5108,5110,5111,5131,5132,5134,5135,5137,5138,
            5158,5159,5161,5162,5164,5165,6643],
 (4,2,32):[32,34,161,169,273], (4,2,64):[64,68,273,321,322,323,338,339],
 (5,2,125):[125,130,651,751,752,753,754,777,778,779],
 (2,2,6):[6,7,15], (2,2,12):[12,14,15,31,37], (2,2,24):[24,28,30,31,63,74,75,77],
 (2,2,48):[48,56,60,62,63,127,148,150,151,154,155,157],
 (3,2,2):[2,13], (3,2,6):[6,13,20], (3,2,18):[18,20,39,73,121],
 (2,3,7):[7,15,31], (2,3,14):[14,15,31,63], (2,3,28):[28,30,31,63,85,127],
 (2,4,3):[3,25,38], (2,4,6):[6,25,38,51], (2,4,12):[12,25,38,51],
 (4,3,3):[3,73], (4,3,7):[7,85,142,341],
 (2,4,5):[5,21], (3,2,4):[4,13], (3,2,12):[12,13,40], (3,2,36):[36,39,40,121,145,146],
 (4,2,5):[5,21], (4,2,10):[10,21,85], (4,2,20):[20,21,85], (4,2,40):[40,42,85,201,341],
 (5,2,2):[2,31], (5,2,3):[3,31], (5,2,6):[6,31],
}
# Remark rem_N_qh2_small: (q,h)=(4,3), Delta=q^{h+2}=1024: 36 numbers
def rem_N_qh2_small():
    q,h=4,3; D=q**(h+2); s={D, D+q**2, q**(2*h)+q**h+1}
    for c in range(1,q):
        for eta in (0,1):
            s.add((q+1)*D+c*q+eta*q**3)
        s.add((q+1)*D+q**3+c*q+1)
    for a in range(q):
        for f,b in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:
            s.add((2*q+1)*D+f*q**3+a*q+b)
    return sorted(s)
EXPECTED[(4,3,1024)] = rem_N_qh2_small()

bad = 0
for (q,h,D), exp in sorted(EXPECTED.items(), key=lambda x:(x[0][2],x[0])):
    t=time.time()
    g = mingens(Aprime_apery(q,h,D), D)
    ok = (g == sorted(exp))
    bad += not ok
    print('(q,h,Delta)=(%d,%d,%d): %d generators, %s  [%.1fs]' % (q,h,D,len(g),'ok' if ok else 'MISMATCH',time.time()-t), flush=True)
    if not ok:
        print('   computed:', g); print('   stated  :', sorted(exp))
print('parameter triples:', len(EXPECTED), ' mismatches:', bad)
sys.exit(1 if bad else 0)
