"""Round 170 experimentalist: hand-checkable form of the eigenlattice NO.  Shares no code with the other two scripts (library
Cartan matrix, sympy nullspace made saturated by brute force over an integer box).  For L = ker g(Phi) in Z^n it prints, for
a | b | a2 (a2 derived equivalent to a), the histogram of C(x,x) mod m over L/mL (a Z-congruence invariant, local at m).
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_hand.py
"""
import sys, os, itertools, collections
sys.path.insert(0, os.getcwd())
import sympy as sp
from quivermutation.coxeterTables import lnaCartanMatrix
x = sp.Symbol("x")
ROWS = [("2302304000", "2400240030", "2302304002", (x + 1) ** 2), ("2222240030", "2230240000", "2222040030", (x + 1) ** 2),
        ("2222302300", "2224002230", "2222302302", (x + 1) ** 2), ("2222303030", "2302500030", "2220303030", (x + 1) ** 2 * (x ** 2 + 1)),
        ("2223023030", "2230302230", "2223003030", (x + 1) ** 2 * (x ** 2 + 1))]
def lattice(M):
    """saturated basis: start from cleared nullspace vectors, adjoin sum(c_i v_i)/p until every maximal-minor gcd is 1."""
    V = [v * sp.ilcm(*[t.q for t in v]) for v in M.nullspace()]; V = [v / sp.igcd(*v) for v in V]
    while True:
        r = len(V); W = sp.Matrix.hstack(*V); g = sp.igcd(*[W.extract(list(c), list(range(r))).det() for c in itertools.combinations(range(W.rows), r)])
        if g == 1: return V
        p = min(sp.factorint(g))
        for c in itertools.product(range(p), repeat=r):
            s = sum((ci * v for ci, v in zip(c, V)), sp.zeros(W.rows, 1))
            if any(c) and all(t % p == 0 for t in s):
                V[max(i for i in range(r) if c[i])] = s / p; break
for a, b, a2, g in ROWS:
    print(f"a={a} b={b} L=ker {g}")
    for nm, d in (("a", a), ("b", b), ("a2", a2)):
        C = sp.Matrix(lnaCartanMatrix(12, tuple(map(int, d)))); Phi = -C.T.inv() * C; M = sp.zeros(12)
        for c in sp.Poly(g, x).all_coeffs(): M = M * Phi + c * sp.eye(12)
        V = lattice(M); W = sp.Matrix.hstack(*V); G = W.T * C * W; r = len(V); Gi = [[int(t) for t in G.row(i)] for i in range(r)]
        h = {m: sorted(collections.Counter(sum(v[i] * Gi[i][j] * v[j] for i in range(r) for j in range(r)) % m for v in itertools.product(range(m), repeat=r)).items()) for m in (2, 3, 4)}
        print(f"  {nm:2s} basis={[list(map(int, v)) for v in V]}\n     C|L={Gi}\n     C(x,x) mod 2 {h[2]}  mod 3 {h[3]}  mod 4 {h[4]}")
