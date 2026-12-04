"""Appendix app_N_sets: line spreads of PG(5,2) with property (ii) of Proposition prop_line_spreads_PG52 (every solid contains
1 or 5 lines of the spread, equivalently the spread is normal). Usage: python3 line_spreads_PG52.py normal
Exhaustive search of the normal spreads containing two fixed skew lines L1, L2: the paper states that there are exactly 64.
The number of Desarguesian line spreads containing two given skew lines is |GL(6,2)|/|GammaL(3,4)| * C(21,2) / (number of pairs of
skew lines), computed at the end; since every Desarguesian spread is normal and GL(6,2) is transitive on pairs of skew lines,
the 64 normal spreads are the Desarguesian ones.
Other mode: python3 line_spreads_PG52.py random N seed timelimit (random line spreads, solid statistics)."""
import sys, random, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import gcd
from functools import reduce
from pg import PG

G = PG(6, 2)
LINES = G.sub[2]; SOLIDS = G.sub[4]; HYPS = G.sub[5]
NP = G.np; FULL = (1 << NP) - 1
through = [[L for L in LINES if L >> p & 1] for p in range(NP)]

def span2(L1, L2):
    return G.join(L1, L2)

def normal_search(L1, L2, limit=None):
    found = []
    K0 = span2(L1, L2)
    def ok_with(chosen, solids, L):
        # L must be inside or disjoint from every forced solid
        for K in solids:
            if (L & K) and (L & ~K): return False
        return True
    def rec(chosen, covered, solids):
        if covered == FULL:
            found.append(frozenset(chosen)); return
        # choose uncovered point with fewest candidates
        best = None
        for p in range(NP):
            if covered >> p & 1: continue
            cand = [L for L in through[p] if not (L & covered) and ok_with(chosen, solids, L)]
            if best is None or len(cand) < len(best[1]):
                best = (p, cand)
                if len(cand) <= 1: break
        p, cand = best
        for L in cand:
            newsol = [span2(L, M) for M in chosen]
            # every chosen line must be inside or disjoint from the new solids
            good = all(not ((M & K) and (M & ~K)) for K in newsol for M in chosen + [L])
            if not good: continue
            rec(chosen + [L], covered | L, solids + [K for K in newsol if K not in solids])
    rec([L1, L2], L1 | L2, [K0])
    return found

def desarguesian_standard():
    # F_4 = F_2[w]/(w^2+w+1); coordinate pairs (a,b) = a + b w ; multiplication by w: (a,b)->(b,a+b)
    S = set()
    for vec in G.vecs:
        out = []
        for i in range(3):
            a, b = vec[2*i], vec[2*i+1]; out += [b, (a+b) % 2]
        w = G.pidx[G.norm(out)]; w2 = G.pidx[G.norm([x ^ y for x, y in zip(vec, out)])]
        S.add((1 << G.pidx[vec]) | (1 << w) | (1 << w2))
    return frozenset(S)

def random_spread(rng):
    def rec(chosen, covered):
        if covered == FULL: return chosen
        best = None
        for p in range(NP):
            if covered >> p & 1: continue
            cand = [L for L in through[p] if not (L & covered)]
            if best is None or len(cand) < len(best[1]):
                best = (p, cand)
                if len(cand) <= 1: break
        p, cand = best
        rng.shuffle(cand)
        for L in cand:
            r = rec(chosen + [L], covered | L)
            if r: return r
        return None
    return frozenset(rec([], 0))

def stats(sp):
    xs = [sum(1 for L in sp if (L & ~K) == 0) for K in SOLIDS]
    hc = sorted(set(sum(1 for L in sp if (L & ~H) == 0) for H in HYPS))
    # residual divisibility: largest D with M(H)-M(K) = 0 mod D for all solids K < H, all H
    g = 0
    for H in HYPS:
        mh = sum(1 for L in sp if (L & ~H) == 0)
        for K, x in zip(SOLIDS, xs):
            if (K & ~H) == 0: g = gcd(g, mh - x)
    gsol = reduce(gcd, [21 - x for x in xs])
    prof = tuple(xs.count(i) for i in range(6))
    return prof, hc, g, gsol

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "normal":
        L1 = next(L for L in LINES); L2 = next(L for L in LINES if not (L & L1))
        t0 = time.time(); f = normal_search(L1, L2)
        print("normal spreads through two fixed skew lines:", len(f), "distinct:", len(set(f)), "time", round(time.time()-t0, 1))
        D = desarguesian_standard(); print("standard Desarguesian:", stats(D))
        print("all found have the solid profile of the Desarguesian spread:", all(stats(s)[0] == stats(D)[0] for s in f))
        gl=1
        for i in range(6): gl*=(2**6-2**i)
        gam=2*(4**3-1)*(4**3-4)*(4**3-16)
        lines=(2**6-1)*(2**5-1)//3; skew=lines*(lines-1-3*30)//2
        assert (gl//gam*210) % skew == 0
        print("Desarguesian line spreads:", gl//gam, "; containing two given skew lines:", gl//gam*210//skew)
    else:
        N = int(sys.argv[2]); seed = int(sys.argv[3]); tl = float(sys.argv[4])
        rng = random.Random(seed); seen = set(); profs = {}; t0 = time.time()
        while len(seen) < N and time.time() - t0 < tl:
            sp = random_spread(rng)
            if sp in seen: continue
            seen.add(sp)
            st = stats(sp)
            key = (st[0], st[2], st[3])
            profs[key] = profs.get(key, 0) + 1
        print("distinct labelled spreads tested:", len(seen), "time", round(time.time()-t0, 1))
        print("distinct solid-count profiles (#solids with x lines, x=0..5):", len(set(k[0] for k in profs)))
        print("residual gcd values over all (K<H):", sorted(set(k[1] for k in profs)))
        print("solid-divisibility gcd(21-x_K) values:", sorted(set(k[2] for k in profs)))
        print("max number of solids containing 5 lines:", max(k[0][5] for k in profs))
