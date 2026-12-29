"""Round 167 theorist: a natural map between id and T = nu^p[-q] on D^b(A), A an LNA, from a finite check (theorist.md, Lemma E and Theorem N).

A natural transformation F -> G of (enhanced) functors is an element of RHom of A-bimodules; the minimal bimodule resolution of A gives a spectral
sequence with E_1^{k,m} = prod over (x, y) with Ext^k(S_y, S_x) != 0 of Hom^m(F P_x, G P_y).  So a family f_i : F P_i -> G P_i commuting with the arrows
in D^b lifts to a natural map iff its obstruction o in E_2^{2,-1} vanishes, provided  (V3)  Hom^{1-k}(F P_x, G P_y) = 0 for all k >= 3 and all such (x, y).
o is computed at chain level: with homotopies h_i for the squares and n_F, n_G for the path of the relation (x, y),
  o(x, y) = sum_i G(path) h_i F(path) + f_y n_F - n_G f_x  in Hom^{-1}(F P_x, G P_y), asserted to be a cocycle, modulo changes of the h_i.
For each of the two pairs (p1,q1), (p2,q2) this script
  1. checks (V3);  2. solves the squares f_i T(a_i) = a_i f_{i+1} in cohomology (T(a_i) is THE nonzero map up to scalar: dim Hom(T P_{i+1}, T P_i) = 1 is
  asserted, and scalars are absorbed along the line), and cuts the solutions down to those with o = 0;
  3. takes a random one of these and tests that every cone K(P_i) returns with the OTHER pair, exactly.
E_1^{k,-k} = 0 for all k >= 1 means that a natural map is determined by its family f_i; then, where (V3) fails, dim HH^q(A, nu^-p) = dim {o = 0}
(theorist_hh.out) shows that every family with o = 0 lifts.
Engine: maverick_nu2.py (r135) through theorist_cert.py (r163).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/167/theorist_natural.py REL p1,q1 p2,q2 [--prime p] [--back] [--plant=zero|free]
  --back : maps id -> T;   zero : f := 0;   free : a random family f_i that ignores the squares"""
import sys, random, time
import numpy as np
A = sys.argv[1:]; sys.path.insert(0, "workshop/rounds/163"); sys.argv = ["x"]; import theorist_cert as Z
NU, ok, shift, cone, pick, nupow, terms = Z.NU, Z.ok, Z.shift, Z.cone, Z.pick, Z.nupow, Z.terms
if "--prime" in A: i = A.index("--prime"); NU["P"] = int(A[i + 1]); del A[i:i + 2]
back = "--back" in A; plant = next((x[8:] for x in A if x.startswith("--plant=")), None); A = [x for x in A if not x.startswith("--")]
rel = A[0]; pairs = [tuple(map(int, s.split(","))) for s in A[1:3]]
alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = n = alg.n; P = NU["P"]; rng = random.Random(167); t0 = time.time()
mod = lambda iv: NU["minimise"](NU["replace"](NU["stalk"](iv), alg))

class Hom0:
    """H^0 Hom(X, Y): .h, .reps (vectors in C^0), .coord(v) = coordinates of a cocycle modulo boundaries"""
    def __init__(s, X, Y):
        s.X, s.Y = X, Y; s.b, Kr, s.h = Z.hom0(X, Y); s.pos = {e: i for i, e in enumerate(s.b)}; cols = []; s.sb = []
        for t in X.degs():
            for a, u in enumerate(X.T[t]):
                for c, w in enumerate(Y.T.get(t - 1, [])):
                    if not ok(u, w): continue
                    v = np.zeros(len(s.b), dtype=np.int64)
                    if Y.T.get(t):
                        for r in np.nonzero(Y.mat(t - 1)[:, c])[0]:
                            if (t, a, int(r)) in s.pos: v[s.pos[t, a, int(r)]] += Y.mat(t - 1)[r, c]
                    if X.T.get(t - 1):
                        for r in np.nonzero(X.mat(t - 1)[a])[0]:
                            if (t - 1, int(r), c) in s.pos: v[s.pos[t - 1, int(r), c]] += X.mat(t - 1)[a, r]
                    cols.append(v % P); s.sb.append((t, a, c))
        s.B = np.array(cols, dtype=np.int64).T if cols else np.zeros((len(s.b), 0), dtype=np.int64)
        s.reps = NU["extend"](s.B, Kr) if s.b else []; assert len(s.reps) == s.h, "two counts of dim Hom differ"
    def mats(s, v):
        f = {t: np.zeros((len(s.Y.T.get(t, [])), len(s.X.T[t])), dtype=np.int64) for t in s.X.degs()}
        for (t, a, c), x in zip(s.b, v): f[t][c, a] = x
        return f
    def vec(s, f):
        v = np.zeros(len(s.b), dtype=np.int64)
        for t, M in f.items():
            for c, a in zip(*np.nonzero(M)): v[s.pos[t, int(a), int(c)]] = M[c, a]   # KeyError = not a module map
        return v
    def coord(s, v):
        if not s.h: return np.zeros(0, dtype=np.int64)
        k = s.B.shape[1]; M = np.concatenate([s.B, np.array(s.reps, dtype=np.int64).T, v[:, None]], axis=1); R, piv = NU["rref"](M)
        assert k + s.h not in piv, "not a cocycle"
        out = np.zeros(s.h, dtype=np.int64)
        for r, c in enumerate(piv):
            if c >= k: out[c - k] = R[r, -1]
        return out
    def homotopy(s, v):
        """h of degree -1 with d h + h d = v, as {t: X^t -> Y^{t-1}}"""
        k = s.B.shape[1]; R, piv = NU["rref"](np.concatenate([s.B, v[:, None]], axis=1)); assert k not in piv, "not a boundary"
        h = {t: np.zeros((len(s.Y.T.get(t - 1, [])), len(s.X.T[t])), dtype=np.int64) for t in s.X.degs()}
        for r, j in enumerate(piv): t, a, c = s.sb[j]; h[t][c, a] = R[r, -1]
        return h
def comp(g, f, X, Y):
    """g after f : X -> . -> Y, entries of non-overlapping interval pairs dropped (such composites are zero maps)"""
    out = {}
    for t in X.degs():
        if t in g and g[t].shape[1] == f[t].shape[0] and g[t].size and f[t].size: M = NU["mulmod"](g[t], f[t])
        else: M = np.zeros((len(Y.T.get(t, [])), len(X.T[t])), dtype=np.int64)
        for c, a in zip(*np.nonzero(M)):
            if not ok(X.T[t][a], Y.T[t][c]): M[c, a] = 0
        out[t] = M
    return out

PR = {i: mod(alg.proj(i)) for i in range(1, n + 1)}
syz = [(k, x, y) for y in PR for t, L in mod((y, y)).T.items() for k in [-t] if k >= 2 for (x, _) in L]
def dimh(X, Y, m): return Z.hom0(X, shift(Y, m))[2]

def lin(*L):
    """sum of c * f over pairs (c, f), f a dict of matrices"""
    return {t: sum(int(c) * f[t].astype(object) for c, f in L) % P for t in L[0][1]}
def cp(g, f, X, Y, dg=0, df=0):
    """g after f, degrees dg, df in {0, -1}, as {t: X^t -> Y^{t+dg+df}}; entries of non-overlapping interval pairs are zero maps"""
    out = {}
    for t in X.degs():
        y = Y.T.get(t + dg + df, []); M = np.zeros((len(y), len(X.T[t])), dtype=np.int64); G = g.get(t + df)
        if G is not None and G.size and f[t].size: M = NU["mulmod"](G, f[t])
        for c, a in zip(*np.nonzero(M)):
            if not ok(X.T[t][a], y[c]): M[c, a] = 0
        out[t] = M
    return out
def one(X, Y): h = Hom0(X, Y); assert h.h == 1; return h.mats(h.reps[0])
def ident(X): return {t: np.eye(len(X.T[t]), dtype=np.int64) for t in X.degs()}
i64 = lambda f: {t: M.astype(np.int64) for t, M in f.items()}

def natural(p, q):
    """(E_1 groups nonzero at k >= 3), dims of Hom(F P_i, G P_i), dim of compatible families, dim of those with o = 0, dim E_1^{2,-1}, cones, support"""
    T = {i: shift(nupow(PR[i], p), -q) for i in PR}; F, G = (PR, T) if back else (T, PR); R = range(1, n)
    high = (sum(1 for k, x, y in syz if k >= 3 and dimh(F[x], G[y], 1 - k)), sum(1 for k, x, y in syz + [(1, i + 1, i) for i in R] if dimh(F[x], G[y], -k))); rel2 = [(x, y) for k, x, y in syz if k == 2]
    fa = {i: one(F[i + 1], F[i]) for i in R}; ga = {i: one(G[i + 1], G[i]) for i in R}
    def path(W, ar, x, y):                               # W[x] -> W[y], x >= y
        f = ident(W[x])
        for i in range(x - 1, y - 1, -1): f = cp(ar[i], f, W[x], W[i])
        return f
    H = {i: Hom0(F[i], G[i]) for i in PR}; off = {}; N = 0
    for i in PR: off[i] = N; N += H[i].h
    sq = {i: Hom0(F[i + 1], G[i]) for i in R}
    def defect(i, f): return sq[i].vec(i64(lin((1, cp(ga[i], f[i + 1], F[i + 1], G[i])), (-1, cp(f[i], fa[i], F[i + 1], G[i])))))
    def family(z): return {i: i64(lin((1, H[i].mats(np.zeros(len(H[i].b), dtype=np.int64))), *[(z[off[i] + c], H[i].mats(r)) for c, r in enumerate(H[i].reps)])) for i in PR}
    M = np.zeros((sum(sq[i].h for i in R), N), dtype=np.int64)
    for c in range(N): f = family([int(c == d) for d in range(N)]); M[:, c] = np.concatenate([sq[i].coord(defect(i, f)) for i in R])
    K = NU["nullspace"](M, N); dc = K.shape[1]
    W = {e: Hom0(F[e[0]], shift(G[e[1]], -1)) for e in rel2}; e1 = sum(w.h for w in W.values()); do = dc
    if e1 and dc:
        nF = {(x, y): (lambda h, f: h.homotopy(h.vec(f)))(Hom0(F[x], F[y]), path(F, fa, x, y)) for x, y in rel2}
        nG = {(x, y): (lambda h, f: h.homotopy(h.vec(f)))(Hom0(G[x], G[y]), path(G, ga, x, y)) for x, y in rel2}
        def push(x, y, i, h): return cp(path(G, ga, i, y), cp(h, path(F, fa, x, i + 1), F[x], G[i], -1), F[x], G[y], 0, -1)
        O = []                                           # columns: obstruction of each compatible family, then changes of h_i by Hom^{-1}
        for c in range(dc):
            f = family(K[:, c]); h = {i: sq[i].homotopy(defect(i, f)) for i in R}; col = []
            for x, y in rel2:
                o = i64(lin(*[(1, push(x, y, i, h[i])) for i in range(y, x)], (1, cp(f[y], nF[x, y], F[x], G[y], 0, -1)), (-1, cp(nG[x, y], f[x], F[x], G[y], -1))))
                v = W[x, y].vec(o); w = W[x, y]                                        # cocycle test, also when the group is 0
                chk = Z.hom0(F[x], shift(G[y], -1))[1]; assert not v.any() or NU["rank"](np.concatenate([chk, v[:, None]], axis=1)) == chk.shape[1], "o is not a cocycle"
                col.append(w.coord(v))
            O.append(np.concatenate(col))
        for i in R:
            hm = Hom0(F[i + 1], shift(G[i], -1))
            for r in hm.reps: O.append(np.concatenate([W[x, y].coord(W[x, y].vec(push(x, y, i, hm.mats(r)))) if y <= i < x else np.zeros(W[x, y].h, dtype=np.int64) for x, y in rel2]))
        S = NU["nullspace"](np.array(O).T, len(O)); K = NU["mulmod"](K, S[:dc]) if S.shape[1] else K[:, :0]
        do = NU["rank"](K) if K.size else 0
    if plant == "free": z = [rng.randrange(P) for _ in range(N)]
    elif plant == "zero" or not do: z = [0] * N
    else: z = [int(v) for v in NU["mulmod"](K, np.array([[rng.randrange(P)] for _ in range(K.shape[1])], dtype=np.int64))[:, 0]]
    f = family(z); return high, [H[i].h for i in PR], dc, do, e1, {i: cone(F[i], G[i], f[i]) for i in PR}, sum(1 for i in PR if any(z[off[i]:off[i] + H[i].h]))

def returns(C, p, q):
    if not C.degs(): return True
    Y = shift(nupow(C, p), -q)
    return terms(Y) == terms(C) and any(not cone(Y, C, pick(Y, C, rng)[0]).degs() for _ in range(3))

if __name__ == "__main__":
    yes = 0
    for a in (0, 1):
        (p, q), (r, s) = pairs[a], pairs[1 - a]; (high, ker), hs, dc, do, e1, C, nz = natural(p, q); ret = [i for i in PR if returns(C[i], r, s)]
        yes += (not high) and do > 0 and len(ret) == n and not plant
        print("REL %s F_%d %s T=nu^%d[-%d]%s: (V3) %s; dim Hom(F P_i, G P_i) = %s; compatible families: dim %d, with o = 0: dim %d (dim E_1^{2,-1} = %d); E_1^{k,-k} != 0 at %d places; f_i != 0 at %d; K(P_i) returns (%d,%d) at %d of %d  (%.0f s)" % (
            rel, P, "id->T" if back else "T->id", p, q, " plant=" + plant if plant else "", "fails at %d" % high if high else "ok", "".join(map(str, hs)) if max(hs) < 10 else hs, dc, do, e1, ker, nz, r, s, len(ret), n, time.time() - t0), flush=True)
    print("  => hypothesis of Theorem N", "HOLDS" if yes == 2 else "not established")
