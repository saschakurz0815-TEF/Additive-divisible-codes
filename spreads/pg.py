# Projective geometry PG(v-1,q), q prime, subspaces as bitmasks over point indices.
import itertools

class PG:
    def __init__(self, v, q):
        self.v, self.q = v, q
        self.vecs = []          # normalized representatives
        for vec in itertools.product(range(q), repeat=v):
            nz = [x for x in vec if x]
            if nz and nz[0] == 1:
                self.vecs.append(vec)
        self.pidx = {p: i for i, p in enumerate(self.vecs)}
        self.np = len(self.vecs)
        self.sub = {}
        for k in range(0, v+1):
            self.sub[k] = [self.span(B) for B in self._rref(k)]
        self.allsub = [S for k in range(v+1) for S in self.sub[k]]
        self.dimof = {S: k for k in range(v+1) for S in self.sub[k]}

    def norm(self, vec):
        vec = tuple(x % self.q for x in vec)
        a = next((x for x in vec if x), 0)
        if a == 0: return None
        inv = pow(a, self.q-2, self.q)
        return tuple((x*inv) % self.q for x in vec)

    def span(self, B):
        q = self.q; m = 0
        for c in itertools.product(range(q), repeat=len(B)):
            if any(c):
                vec = [sum(c[i]*B[i][j] for i in range(len(B))) for j in range(self.v)]
                m |= 1 << self.pidx[self.norm(vec)]
        return m

    def _rref(self, k):
        v, q = self.v, self.q; res = []
        for piv in itertools.combinations(range(v), k):
            free = [(i, j) for i in range(k) for j in range(v) if j > piv[i] and j not in piv]
            for vals in itertools.product(range(q), repeat=len(free)):
                M = [[0]*v for _ in range(k)]
                for i in range(k): M[i][piv[i]] = 1
                for (i, j), x in zip(free, vals): M[i][j] = x
                res.append(M)
        return res

    def join(self, A, B):
        """span of two subspaces given as bitmasks"""
        # take a basis greedily
        pts = [i for i in range(self.np) if (A | B) >> i & 1]
        basis = []; cur = 0
        for i in pts:
            if not (cur >> i & 1):
                basis.append(self.vecs[i]); cur = self.span(basis)
        return cur

    def dim(self, S):
        return self.dimof[S]
