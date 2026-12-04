#!/usr/bin/env python3
"""usage: nsets.py q h l [tl] : necessary minimal generators for Delta=q^l, move-certificates, and
verification of each certificate by building the multiset of (h-1)-spaces and computing all hyperplane weights."""
import sys, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import nec_min
from tcalc import search
from realize import check
q, h, l = map(int, sys.argv[1:4]); tl = float(sys.argv[4]) if len(sys.argv) > 4 else 120
D = q**l; r = h + l; nec = nec_min(q, h, l, D)
gen = [n for n in sorted(set(nec.values())) if not any((n-a) > 0 and (n-a) >= nec[(n-a) % D] and a >= nec[a % D] for a in range(1, n))]
print((q, h, D), 'necessary minimal generators', gen, flush=True)
miss = []; bad = []
for g in gen:
    if g == D or g == q**(2*h) + q**h + 1: print(f"  {g}: {D}-fold space / field reduction of PG(2,q^h)"); continue
    t0 = time.time()
    R = search(q, h, r, r, D, [g % D], nmax=g, tl=tl, show=False)[g % D]
    if R and R[0] == g:
        T = {i: int(c) for i, c in R[1].items()}
        ok = check(q, h, r, D, R[2], T=T, expect=g, label=f"  {g}: T={T} via {R[2]}")
        if not ok: bad.append(g)
    else: print(f"  {g}: NOT FOUND [{time.time()-t0:.0f}s]", flush=True); miss.append(g)
print('missing:', miss, 'failed verification:', bad, flush=True)
