#!/usr/bin/env python3
"""Chamber-type calculus: generator types (point multisets on a fixed chamber S_1<...<S_v) that are
h-partitionable by explicit moves, and a MILP for the shortest q^{r-1}-divisible type with n = rho mod Delta."""
import sys, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

def gs(q, i): return (q**i - 1)//(q - 1) if i > 0 else 0
def gb(q, n, k):
    if k < 0 or k > n: return 0
    num = den = 1
    for i in range(k): num *= q**(n-i) - 1; den *= q**(i+1) - 1
    return num//den

def generators(q, h, v, kmax=None):
    G = []   # (name, eps dict i->coef)
    def add(name, e): G.append((name, {i: c for i, c in e.items() if c}))
    add('S_h', {h: 1})
    for a in range(0, h):
        for b in range(h + 1, v + 1):          # interval: all (h-1)-spaces X with S_a <= X <= S_b
            top = gb(q, b - a - 1, h - a - 1); low = gb(q, b - a, h - a) - top
            e = {b: top}; e[a] = low if a > 0 else 0
            add(f'I({a},{b})', e)
        for m in range(h, v + 1):              # cone over S_a of a lifted MRD partition of S_i/S_a minus S_m/S_a
            i = m + h - a
            if i <= v and m - a >= h - a:
                e = {i: 1, m: -1}
                if a > 0: e[a] = q**(m - a)
                add(f'MRD({a};{i}-{m})', e)
        for i in range(a + 2*(h - a), v + 1):  # cone over S_a of a Desarguesian spread of S_i/S_a
            if (i - a) % (h - a) == 0:
                N = (q**(i - a) - 1)//(q**(h - a) - 1)
                e = {i: 1}
                if a > 0: e[a] = N - 1
                add(f'Spr({a};{i})', e)
    # move d: k*(chi_{S_{h+1+u}} - chi_B) by k[u] classes/units, B-coefficient m0[h] - k[u+1] + k, B=S_{h+1}
    for u in range(1, v - h):
        for k in range(1, (kmax or q**2) + 1):
            N = k*gs(q, u)
            if h >= 3: m0 = q*(-(-N//q**(h-1)))           # parallel classes (thm_plus_q2)
            else: m0 = q*min(N, 2 if N <= q + 1 else (q + 1)*(-(-N//gs(q, 3))))   # h=2: K = points of B (arc / spread evenly)
            if h >= 4: m0 = min(m0, (q + 1)*(-(-N//(q*q*gs(q, h - 2)))))   # quadrangle units
            e = {h + 1 + u: k, h + 1: m0*gs(q, h) - k*gs(q, u + 1)}
            add(f'd(k={k},u={u},m0={m0})', e)
    return G

def card(q, e): return sum(c*gs(q, i) for i, c in e.items())

def search(q, h, v, r, Delta, rhos, nmax=None, kmax=None, tl=60, show=True):
    """min n = #T/[h] with T in the generator semigroup, q^{r-i} | eps_i (i<r), n = rho mod Delta"""
    G = generators(q, h, v, kmax)
    ng = len(G); H = gs(q, h)
    res = {}
    for rho in rhos:
        # variables: x_g (ng), y_i (r-1 divisibility witnesses, free ints), z (n = rho + Delta z)
        nv = ng + (r - 1) + 1
        A = []; lb = []; ub = []
        for i in range(1, r):                 # sum_g x_g e_g[i] - q^{r-i} y_i = 0
            row = np.zeros(nv); 
            for j, (nm, e) in enumerate(G): row[j] = e.get(i, 0)
            row[ng + i - 1] = -q**(r - i); A.append(row); lb.append(0); ub.append(0)
        row = np.zeros(nv)                    # n = sum x_g card_g/[h] = rho + Delta z
        for j, (nm, e) in enumerate(G): row[j] = card(q, e)/H
        row[-1] = -Delta; A.append(row); lb.append(rho); ub.append(rho)
        # point multiplicities are non-negative automatically (sums of partitions)
        cost = np.zeros(nv); 
        for j, (nm, e) in enumerate(G): cost[j] = card(q, e)/H
        lo = np.concatenate([np.zeros(ng), -np.inf*np.ones(r - 1), [0]])
        hi = np.concatenate([np.inf*np.ones(ng), np.inf*np.ones(r - 1), [np.inf if nmax is None else nmax//Delta]])
        sol = milp(cost, constraints=LinearConstraint(np.array(A), lb, ub), integrality=np.ones(nv),
                   bounds=Bounds(lo, hi), options={'time_limit': tl})
        if sol.x is None: res[rho] = None; continue
        x = [int(round(t)) for t in sol.x[:ng]]
        T = {}
        for j, (nm, e) in enumerate(G):
            for i, c in e.items(): T[i] = T.get(i, 0) + x[j]*c
        tot = sum(c*gs(q, i) for i, c in T.items())
        okx = all(t >= 0 for t in x) and tot % H == 0 and all(T.get(i, 0) % q**(r - i) == 0 for i in range(1, r))
        n = tot//H
        if not okx or n % Delta != rho % Delta or n == 0: res[rho] = None; continue
        used = [(G[j][0], int(x[j])) for j in range(ng) if x[j]]
        res[rho] = (n, {i: c for i, c in sorted(T.items()) if c}, used, sol.status)
        if show: print(f"rho={rho}: n={n} T={res[rho][1]} via {used} st={sol.status}", flush=True)
    return res

if __name__ == '__main__':
    q, h, v, r, Delta = map(int, sys.argv[1:6])
    rhos = range(1, Delta) if len(sys.argv) < 7 else [int(x) for x in sys.argv[6].split(',')]
    search(q, h, v, r, Delta, rhos)
