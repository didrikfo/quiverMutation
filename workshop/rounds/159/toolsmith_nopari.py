"""Round 159 (toolsmith): run F-055's reproduce scripts without cypari.

The round-097/099 code (maverick_cartanZ.py, maverick_iso140.py), which F-055's reproduce script
workshop/rounds/110/skeptic_qsno.py imports, does `from cypari import pari` and uses six PARI calls:
  matrix(m, n, entries)   entries row by row; M[i, j], M.mattranspose(), M * M
  matsize(M)              [rows, cols]
  matkerint(M)            a Z-basis (columns, LLL-reduced) of {x in Z^n : M x = 0}
  qflllgram(G)            unimodular U with U^T G U LLL-reduced (G positive definite integer Gram)
  qfminim(G, B, m, 0)     [2 * #pairs, max norm, columns = one of each pair +-x, 0 < x^T G x <= B]
  matdet(M)               exact integer determinant
  allocatemem(b)          no-op
This file supplies them in exact integer / rational Python (the short-vector enumeration uses floats only to prune,
with a margin, and every vector is accepted on its exact integer norm), installs them as module `cypari`, and runs
the given script unchanged. Nothing in the original scripts is edited.

usage (repository root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/159/toolsmith_nopari.py workshop/rounds/110/skeptic_qsno.py 12 50
  timeout 10m .venv/bin/python workshop/rounds/159/toolsmith_nopari.py selftest     # unit checks + planted errors
Planted errors (env TOOLSMITH_PLANT): 'nosat' = matkerint returns a non-saturated kernel (each primitive Q-basis
vector, no saturation step); 'drop' = qfminim drops its last vector.
"""
import sys, os, types, math, runpy
from fractions import Fraction

PLANT = os.environ.get('TOOLSMITH_PLANT', '')


class Mat:
    def __init__(self, rows):
        self.a = [list(r) for r in rows]
        self.m = len(self.a); self.n = len(self.a[0]) if self.a else 0
    def __getitem__(self, ij):
        i, j = ij; return self.a[i][j]
    def mattranspose(self):
        return Mat([[self.a[i][j] for i in range(self.m)] for j in range(self.n)])
    def __mul__(self, o):
        bt = list(zip(*o.a))
        return Mat([[sum(x * y for x, y in zip(r, c)) for c in bt] for r in self.a])
    def cols(self):
        return [[self.a[i][j] for i in range(self.m)] for j in range(self.n)]
    @staticmethod
    def fromCols(cs, m):
        return Mat([[c[i] for c in cs] for i in range(m)])


def lllGram(G, delta=Fraction(99, 100)):
    """Exact LLL on a positive (semi)definite integer Gram matrix; returns (U as list of columns, reduced Gram).
    Zero vectors (dependencies) are not expected and are asserted against."""
    k = len(G)
    b = [[1 if i == j else 0 for i in range(k)] for j in range(k)]        # columns of U
    g = [[Fraction(G[i][j]) for j in range(k)] for i in range(k)]
    def gso():
        mu = [[Fraction(0)] * k for _ in range(k)]; B = [Fraction(0)] * k
        for i in range(k):
            for j in range(i):
                mu[i][j] = (g[i][j] - sum(mu[j][l] * mu[i][l] * B[l] for l in range(j))) / B[j]
            B[i] = g[i][i] - sum(mu[i][l] ** 2 * B[l] for l in range(i))
            assert B[i] > 0, 'Gram not positive definite'
        return mu, B
    def addcol(i, j, c):          # b_i += c b_j
        if c == 0: return
        b[i] = [x + c * y for x, y in zip(b[i], b[j])]
        gi = [g[i][l] + c * g[j][l] for l in range(k)]
        gi[i] = g[i][i] + 2 * c * g[i][j] + c * c * g[j][j]
        for l in range(k):
            if l != i: g[i][l] = g[l][i] = gi[l]
        g[i][i] = gi[i]
    def swap(i, j):
        b[i], b[j] = b[j], b[i]; g[i], g[j] = g[j], g[i]
        for r in g: r[i], r[j] = r[j], r[i]
    i = 1; mu, B = gso()
    while i < k:
        for j in range(i - 1, -1, -1):
            c = -round(mu[i][j])
            if c: addcol(i, j, c); mu, B = gso()
        if B[i] >= (delta - mu[i][i - 1] ** 2) * B[i - 1]: i += 1
        else: swap(i, i - 1); mu, B = gso(); i = max(i - 1, 1)
    return b, [[int(x) for x in r] for r in g]


def kernelZ(A, m, n):
    """Z-basis of {x in Z^n : A x = 0}, A an m x n integer row list; columns, LLL-reduced (Euclidean)."""
    R = [[Fraction(v) for v in row] for row in A]; piv = []; r = 0
    for c in range(n):                       # RREF over Q
        p = next((i for i in range(r, m) if R[i][c] != 0), None)
        if p is None: continue
        R[r], R[p] = R[p], R[r]; inv = 1 / R[r][c]; R[r] = [x * inv for x in R[r]]
        for i in range(m):
            if i != r and R[i][c] != 0:
                f = R[i][c]; R[i] = [x - f * y for x, y in zip(R[i], R[r])]
        piv.append(c); r += 1
        if r == m: break
    free = [c for c in range(n) if c not in set(piv)]; k = len(free)
    if k == 0: return []
    rows = [[-R[i][f] for f in free] for i in range(len(piv))]   # x_piv[i] = rows[i] . c, x_free = c
    if PLANT == 'nosat':
        Bc = []
        for j in range(k):                   # primitive integer multiple of each Q-basis vector: not saturated
            col = [rows[i][j] for i in range(len(piv))]
            d = math.lcm(*[x.denominator for x in col]) if col else 1
            Bc.append([d if l == j else 0 for l in range(k)])
    else:
        Bc = [[1 if l == j else 0 for l in range(k)] for j in range(k)]   # columns, in c-coordinates
        for row in rows:                     # intersect with {c : row . c in Z}
            v = [sum(row[l] * bj[l] for l in range(k)) for bj in Bc]
            D = math.lcm(*[x.denominator for x in v])
            if D == 1: continue
            a = [int(x * D) % D for x in v]
            for j in range(1, k):            # unimodular column ops: a -> (gcd, 0, ..., 0)
                if a[j] == 0: continue
                g_, s, t = _egcd(a[0], a[j]); u, w = a[0] // g_, a[j] // g_
                b0, bj = Bc[0], Bc[j]
                Bc[0] = [s * x + t * y for x, y in zip(b0, bj)]; Bc[j] = [-w * x + u * y for x, y in zip(b0, bj)]
                a[0], a[j] = g_, 0
            Bc[0] = [x * (D // math.gcd(a[0], D)) for x in Bc[0]]
    X = []
    for bj in Bc:
        x = [0] * n
        for l, f in enumerate(free): x[f] = bj[l]
        for i, p in enumerate(piv):
            v = sum(rows[i][l] * bj[l] for l in range(k)); assert v.denominator == 1; x[p] = int(v)
        X.append(x)
    for x in X:                              # exact check A x = 0
        assert all(sum(A[i][j] * x[j] for j in range(n) if x[j]) == 0 for i in range(m))
    G = [[sum(p * q for p, q in zip(x, y)) for y in X] for x in X]
    U, _ = lllGram(G)
    return [[sum(U[j][l] * X[l][i] for l in range(k)) for i in range(n)] for j in range(k)]


def _egcd(a, b):
    if b == 0: return (abs(a), (1 if a >= 0 else -1), 0)
    g, s, t = _egcd(b, a % b); return (g, t, s - (a // b) * t)


def shortVectors(G, Bnd):
    """All x != 0 in Z^k with x^T G x <= Bnd (G integer, positive definite), one of each pair +-x."""
    k = len(G); q = [[0.0] * k for _ in range(k)]
    for i in range(k):                       # Cohen Alg. 2.7.6 (float), used only to prune
        for j in range(i, k): q[i][j] = float(G[i][j])
    for i in range(k):
        for j in range(i + 1, k): q[j][i] = q[i][j]; q[i][j] = q[i][j] / q[i][i]
        for l in range(i + 1, k):
            for j in range(l, k): q[l][j] -= q[l][i] * q[i][j]
    C = float(Bnd) * (1 + 1e-9) + 1.0       # margin: the float prune never cuts a true vector
    out = []; x = [0] * k
    def rec(i, rem):
        c = -sum(q[i][j] * x[j] for j in range(i + 1, k))
        r = math.sqrt(max(rem, 0.0) / q[i][i]) + 1e-9
        for xi in range(math.ceil(c - r), math.floor(c + r) + 1):
            x[i] = xi; t = rem - q[i][i] * (xi - c) ** 2
            if t < -1e-9 * C: continue
            if i == 0:
                if any(x):
                    nz = next(v for v in reversed(x) if v)
                    if nz > 0:
                        e = sum(G[a][b_] * x[a] * x[b_] for a in range(k) for b_ in range(k) if x[a] and x[b_])
                        if 0 < e <= Bnd: out.append(list(x))
            else: rec(i - 1, t)
        x[i] = 0
    rec(k - 1, C)
    return out


class _Pari:
    def allocatemem(self, *a): pass
    def matrix(self, m, n, entries):
        e = [int(v) for v in entries]; assert len(e) == m * n
        return Mat([e[i * n:(i + 1) * n] for i in range(m)])
    def matsize(self, M): return [M.m, M.n]
    def matkerint(self, M):
        K = kernelZ(M.a, M.m, M.n); return Mat.fromCols(K, M.n) if K else Mat([[] for _ in range(M.n)])
    def qflllgram(self, G):
        U, _ = lllGram(G.a); return Mat.fromCols(U, G.m)
    def qfminim(self, G, B, maxc, flag=0):
        assert flag == 0
        V = shortVectors(G.a, int(B))
        if PLANT == 'drop' and V: V = V[:-1]
        mx = max((sum(G.a[i][j] * v[i] * v[j] for i in range(G.m) for j in range(G.m)) for v in V), default=0)
        V = V[:maxc // 2]
        return [2 * len(V), mx, Mat.fromCols(V, G.m) if V else Mat([[] for _ in range(G.m)])]
    def matdet(self, M):                     # Bareiss
        a = [r[:] for r in M.a]; n = M.m; sgn = 1; prev = 1
        for c in range(n - 1):
            p = next((i for i in range(c, n) if a[i][c]), None)
            if p is None: return 0
            if p != c: a[c], a[p] = a[p], a[c]; sgn = -sgn
            for i in range(c + 1, n):
                for j in range(c + 1, n): a[i][j] = (a[i][j] * a[c][c] - a[i][c] * a[c][j]) // prev
            prev = a[c][c]
        return sgn * a[n - 1][n - 1]


pari = _Pari()


def install():
    mod = types.ModuleType('cypari'); mod.pari = pari; sys.modules['cypari'] = mod


def selftest():
    import itertools, random
    assert pari.matdet(pari.matrix(3, 3, [2, 0, 1, 1, 3, 2, 1, 1, 2])) == 6
    K = pari.matkerint(pari.matrix(1, 2, [2, -2])); assert K.cols() in ([[1, 1]], [[-1, -1]])
    K = pari.matkerint(pari.matrix(2, 4, [2, 4, 0, 6, 0, 3, 3, 3]))   # kernel needs saturation
    rng = random.Random(1)
    for t in range(30):                      # brute force: every small kernel vector is a Z-combination of K
        m, n = rng.randint(1, 3), rng.randint(3, 5)
        A = [[rng.randint(-4, 4) for _ in range(n)] for _ in range(m)]
        K = kernelZ(A, m, n); k = len(K)
        for x in itertools.product(range(-3, 4), repeat=n):
            if all(sum(A[i][j] * x[j] for j in range(n)) == 0 for i in range(m)) and k:
                M = [[Fraction(K[c][i]) for c in range(k)] + [Fraction(x[i])] for i in range(n)]
                # solve K c = x over Q, check integrality
                sol = _solve(M, n, k)
                assert sol is not None and all(s.denominator == 1 for s in sol), (A, K, x)
    for t in range(20):                      # short vectors vs brute force
        k = 4; L = [[rng.randint(-3, 3) for _ in range(k)] for _ in range(k)]
        if pari.matdet(Mat(L)) == 0: continue
        G = [[sum(L[a][i] * L[a][j] for a in range(k)) for j in range(k)] for i in range(k)]
        Bd = rng.randint(5, 40); V = shortVectors(G, Bd)
        U, Gr = lllGram(G); assert abs(pari.matdet(Mat.fromCols(U, k))) == 1
        bf = 0   # brute force on y = L x (|y|^2 <= Bd <= 40, so |y_i| <= 6), x = L^-1 y must be integral
        for y in itertools.product(range(-6, 7), repeat=k):
            if 0 < sum(v * v for v in y) <= Bd:
                M = [[Fraction(L[i][c]) for c in range(k)] + [Fraction(y[i])] for i in range(k)]
                s = _solve(M, k, k)
                if s is not None and all(v.denominator == 1 for v in s): bf += 1
        assert 2 * len(V) == bf, (G, Bd, len(V), bf)
    print('selftest ok (matdet, matkerint saturation + 30 brute-force kernels, 20 brute-force qfminim, LLL unimodular)')


def _solve(M, n, k):
    M = [r[:] for r in M]; r = 0; pc = []
    for c in range(k):
        p = next((i for i in range(r, n) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; M[r] = [x / M[r][c] for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] != 0: f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        pc.append(c); r += 1
    if any(M[i][k] != 0 for i in range(r, n)): return None
    return [M[i][k] for i in range(r)]


if __name__ == '__main__':
    if sys.argv[1:2] == ['selftest']: selftest(); sys.exit()
    install(); script = sys.argv[1]; sys.argv = sys.argv[1:]
    sys.path.insert(0, '.')
    runpy.run_path(script, run_name='__main__')
