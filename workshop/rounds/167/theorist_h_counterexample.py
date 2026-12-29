"""Round 167 theorist: X = S1 + S3 at N_14(6), p' = 6 is a pair case with [C] fixed at some p2 in per whose cone has unbounded orbit, so (H) needs "X indecomposable".
S1 and S3 alone are run as controls.  K0 is also computed exactly from the Cartan matrix (no nu code).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/167/theorist_h_counterexample.py [--prime p]"""
import sys, random
A = sys.argv[1:]; sys.path.insert(0, "workshop/rounds/163"); sys.argv = ["x"]; import theorist_cert as Z, sympy as sp
NU, shift, cone, pick, nupow, terms = Z.NU, Z.shift, Z.cone, Z.pick, Z.nupow, Z.terms
if "--prime" in A: NU["P"] = int(A[A.index("--prime") + 1])
alg = NU["Alg"]("666666660000"); NU["ALG"] = alg; NU["NV"] = n = alg.n; rng = random.Random(1); PER = [6, 11, 12, 22]
S = {i: NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg)) for i in range(1, n + 1)}
def h0(X, Y): return Z.hom0(X, Y)[2]
def add(X, Y): return cone(shift(X, -1), Y, {t: __import__("numpy").zeros((len(Y.T.get(t, [])), len(shift(X, -1).T[t])), dtype="int64") for t in shift(X, -1).degs()})   # cone of the zero map X[-1] -> Y
def homs(X, Y):
    d = {m: h0(X, shift(Y, m)) for m in range(min(Y.degs()) - max(X.degs()) - 1, max(Y.degs()) - min(X.degs()) + 2)}; return {m: h for m, h in d.items() if h}
def cls(X):
    v = [0] * n
    for t in X.degs():
        for iv in X.T[t]: v[iv[0] - 1] += (-1) ** (t % 2)
    return tuple(v)
def size(X): return sum(len(X.T[t]) for t in X.degs())
def width(X): return max(X.degs()) - min(X.degs()) + 1
def iso(X, Y): return terms(X) == terms(Y) and any(not cone(X, Y, pick(X, Y, rng)[0]).degs() for _ in range(3))
print("F_%d, N_14(6), projective tops of S1: %s" % (NU["P"], {t: S[1].T[t] for t in S[1].degs()}))
for name, X in (("S1", S[1]), ("S3", S[3]), ("S1+S3", add(S[1], S[3]))):
    N = nupow(X, 6); f, g = homs(N, X), homs(X, N); print("%s: End^* X = %s; Hom^*(nu^6 X, X) = %s; Hom^*(X, nu^6 X) = %s" % (name, homs(X, X), f, g))
    if sorted((sum(f.values()), sum(g.values()))) != [0, 1]: print("   not a pair case"); C = X
    else:
        (m, _), = (f or g).items(); U, V = (shift(N, -m), X) if f else (X, shift(N, m)); C = cone(U, V, pick(U, V, rng)[0])
    c = cls(C); Y, k, fix, ret = C, 0, [], []
    for p in PER:
        Y = nupow(Y, p - k); k = p
        if cls(Y) in (c, tuple(-x for x in c)): fix.append(p)
        if width(Y) == width(C) and iso(shift(Y, min(Y.degs()) - min(C.degs())), C) or iso(shift(Y, min(C.degs()) - min(Y.degs())), C): ret.append(p)
    row, Y, k = [], C, 0
    for p in range(22, 111, 22): Y = nupow(Y, p - k); k = p; row.append((p, size(Y), width(Y)))
    print("   %s: class fixed up to sign at %s, returns at %s; (k, terms, width) of nu^k: start %s, %s" % ("cone C" if C is not X else "X itself", fix, ret, (size(C), width(C)), row))
    if name == "S1+S3" and C is not X: print("   dim Hom(S1, C[m]) = %s, dim Hom(C, S1[m]) = %s" % (homs(S[1], C), homs(C, S[1])))
# exact K0: P_i has composition factors i..U[i]; [nu P_i] = [I_i]
CM = sp.Matrix(n, n, lambda s, i: int(int(i) <= int(s) <= alg.U[int(i) + 1] - 1)); I = sp.Matrix(n, n, lambda s, i: int(CM[i, s])); Phi = I * CM.inv()
x = sp.zeros(n, 1); x[0] = x[2] = 1
for sg in (1, -1):
    c = Phi**6 * x + sg * x; print("exact K0: [nu^6 X] %s [X] fixed up to sign at p2 in %s" % ("+" if sg > 0 else "-", [p for p in range(1, 133) if Phi**p * c in (c, -c)][:8]))
