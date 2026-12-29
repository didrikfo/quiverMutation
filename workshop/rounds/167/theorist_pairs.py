"""Round 167 theorist: every pair-case map at p1 between uniserials X and nu^p1 X[-q], all q: does the cone return, at which p2, and where is its K0 class fixed?
(checks Corollary N' on all uniserials, and covers the half periods p1 = 6, 8 that it does not reach.)  Pair case: Hom^* between X and nu^p1 X is one-dimensional
one way and 0 the other way.  usage (repo root): timeout 10m .venv/bin/python workshop/rounds/167/theorist_pairs.py REL p1,p1',.. p2,p2',.. [--prime p]"""
import sys, random, time, collections
A = sys.argv[1:]; sys.path.insert(0, "workshop/rounds/163"); sys.argv = ["x"]; import theorist_cert as Z
NU, shift, cone, pick, nupow, terms = Z.NU, Z.shift, Z.cone, Z.pick, Z.nupow, Z.terms
if "--prime" in A: i = A.index("--prime"); NU["P"] = int(A[i + 1]); del A[i:i + 2]
rel = A[0]; P1, P2 = [list(map(int, s.split(","))) for s in A[1:3]]; alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = n = alg.n; rng = random.Random(1); t0 = time.time()
mod = lambda iv: NU["minimise"](NU["replace"](NU["stalk"](iv), alg))
def homs(X, Y):
    """{m: dim Hom(X, Y[m])}"""
    d = {m: Z.hom0(X, shift(Y, m))[2] for m in range(min(Y.degs()) - max(X.degs()), max(Y.degs()) - min(X.degs()) + 1)}; return {m: h for m, h in d.items() if h}
def iso(X, Y): return terms(X) == terms(Y) and any(not cone(X, Y, pick(X, Y, rng)[0]).degs() for _ in range(3))
def cls(X):
    v = [0] * (n + 1)
    for t in X.degs():
        for iv in X.T[t]: v[iv[0]] += (-1) ** (t % 2)
    return tuple(v)
def fixed(C):
    """the p2 of the list at which the K0 class of the cone is fixed up to sign"""
    out, Y, k, c = [], C, 0, cls(C)
    for p in P2:
        Y = nupow(Y, p - k); k = p
        if cls(Y) in (c, tuple(-x for x in c)): out.append(p)
    return "class fixed at " + str(out)
def first(C):
    if not C.degs(): return "C = 0"
    Y, k = C, 0
    for p in P2:
        Y = nupow(Y, p - k); k = p; q = min(C.degs()) - min(Y.degs())
        if iso(shift(Y, -q), C): return (p, q)
    return "no return at " + str(P2)
for p1 in P1:
    tab = collections.Counter(); dims = collections.Counter(); bad = []
    for a in range(1, n + 1):
        for b in range(a, alg.U[a] + 1):
            X = mod((a, b)); N = nupow(X, p1); f, g = homs(N, X), homs(X, N); dims[sum(f.values()), sum(g.values())] += 1
            if sorted((sum(f.values()), sum(g.values()))) != [0, 1]: continue
            (m, _), = (f or g).items(); S, T = (shift(N, -m), X) if f else (X, shift(N, m)); C = cone(S, T, pick(S, T, rng)[0])
            tab["->X" if f else "X->", "q1 = %d" % (m if f else -m), first(C), fixed(C)] += 1
            if first(C)[0] == 'n': bad.append((a, b))
    print("REL %s F_%d p1 = %d: %d uniserials, pair case at %d; (direction, q1, first return of the cone in %s, K0): %s | dims (nuX->X, X->nuX): %s; X with no return: %s  (%.0f s)" % (rel, NU["P"], p1, sum(dims.values()), sum(tab.values()), P2, dict(tab), dict(dims), bad, time.time() - t0), flush=True)
