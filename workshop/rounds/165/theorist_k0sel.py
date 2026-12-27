"""Round 165 theorist: select the LNAs of length n whose Coxeter matrix Phi has finite order (exact integer check Phi^L = 1).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_k0sel.py N OUT     # OUT: lines "string  maximal-indices  L"
"""
import sys, math, collections
import numpy as np, sympy as sp
from quivermutation import nakayama
x = sp.symbols("x")

def cartans(rels, n):
    """C[a, i, j] = 1 iff the path i -> j is nonzero"""
    C = np.zeros((len(rels), n, n), dtype=np.int64)
    for a, rel in enumerate(rels):
        end = n                                       # last vertex reached from i
        for i in range(n, 0, -1):
            if i <= len(rel) and rel[i - 1]: end = min(end, i + rel[i - 1] - 1)
            C[a, i - 1, i - 1:end] = 1
    return C

def phi(C):
    """-C^{-T} C (conjugate/transpose conventions do not change order or chi)"""
    Ci = np.rint(np.linalg.inv(C.astype(float))).astype(np.int64)
    assert (Ci @ C == np.eye(C.shape[1], dtype=np.int64)).all()
    return -np.transpose(Ci, (0, 2, 1)) @ C

def charpolys(F):
    """Faddeev-LeVerrier, exact"""
    n = F.shape[1]; I = np.eye(n, dtype=np.int64); M = np.broadcast_to(I, F.shape).copy(); cs = [np.ones(len(F), dtype=np.int64)]
    for k in range(1, n + 1):
        FM = F @ M; t = np.trace(FM, axis1=1, axis2=2); assert (t % k == 0).all(); c = -t // k; cs.append(c); M = FM + c[:, None, None] * I
    assert not M.any()                                # Cayley-Hamilton: catches overflow
    return np.stack(cs, 1)

def indices(co):
    out = []
    for f, m in sp.factor_list(sp.Poly([int(c) for c in co], x).as_expr())[1]:
        P = sp.Poly(f, x)
        if not P.is_cyclotomic: return None
        out.append(next(k for k in range(1, 1000) if sp.totient(k) == P.degree() and sp.cyclotomic_poly(k, x) == P.as_expr()))
    return sorted(out)

if __name__ == "__main__":
    n = int(sys.argv[1]); rels = [tuple(r) for r in nakayama.allRelationLengths(n)]; memo = {}; out = open(sys.argv[2], "w"); tot = collections.Counter()
    for s in range(0, len(rels), 20000):
        R = rels[s:s + 20000]; F = phi(cartans(R, n)); P = charpolys(F)
        for r, f, c in zip(R, F, P):
            c = tuple(c)
            if c not in memo: memo[c] = indices(c)
            ix = memo[c]
            if ix is None: tot["noncyclotomic"] += 1; continue
            L = math.lcm(*ix); X = np.eye(n, dtype=np.int64); B = f.copy(); e = L
            while e:
                if e & 1: X = X @ B
                B = B @ B; e >>= 1
            if (X != np.eye(n)).any(): tot["cyclotomic, infinite order"] += 1; continue
            M = [i for i in ix if not any(j != i and j % i == 0 for j in ix)]
            tot["finite order, %d maximal indices" % len(M)] += 1
            print(",".join(map(str, r)), ",".join(map(str, M)), L, file=out)
    print("n=%d: %d LNAs, %d chi; %s" % (n, len(rels), len(memo), dict(tot)))
