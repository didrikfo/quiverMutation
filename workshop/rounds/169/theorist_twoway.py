"""Round 169 theorist, answer to the referee: exceptional X outside V_1, V_2 with Hom^*(T'X, X) = k, split by whether Hom^*(X, T'X) = 0 ("one-way", rows b and c) or not ("two-way", dropped by theorist_half.py).
KEY of a printed line: m = degree of f; h1 = dim Hom^0(T_1 X, X); fT'f = is f o T'f != 0 (only at m = the half-period shift, else "-"); class = p at which [C] is fixed; return = first (p,q) with nu^p C ~ C[q], None = none in the list.
T'f = any nonzero map T'^2 X -> T'X, unique up to scalar.  The uniserials that do not return are listed by name (a,b).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/169/theorist_twoway.py REL p1,q1 p2,q2 p',m list NRANDOM [--prime p] [--seed s]"""
import sys, io, contextlib, collections, time
A = sys.argv; NR = int(A[6]); A[6] = "0"; t0 = time.time()
sys.path.insert(0, "workshop/rounds/169")
with contextlib.redirect_stdout(io.StringIO()): import theorist_half as H
H.NR = NR; H.rng.seed(H.seed); c = collections.Counter(); names = collections.defaultdict(list)
U = [(a, b) for a in range(1, H.n + 1) for b in range(a, H.alg.U[a] + 1)]          # the order in which objects() yields the uniserials
for i, (kind, X) in enumerate(H.objects()):
    if H.homs(X, X) != {0: 1}: continue
    S = H.nupow(X, H.TH[0]); f = H.homs(S, X)
    if sum(f.values()) != 1 or H.iso(H.T(X, H.T1), X) or H.iso(H.T(X, H.T2), X): continue
    (m, _), = f.items(); S = H.shift(S, -m); g = H.homs(X, S); way = "two-way" if g else "one-way"
    F = H.Hom0(S, X); fm = F.mats(F.reps[0]); r, fix = H.ret(H.cone(S, X, fm), H.PL); h1 = H.Hom0(H.T(X, H.T1), X).h; nz = "-"
    if m == H.TH[1]:
        S2 = H.T(S, H.TH); G = H.Hom0(S2, S); assert G.h == 1; h = H.Hom0(S2, X)
        nz = bool(h.h) and bool(h.coord(h.vec(H.W.i64(H.W.cp(fm, G.mats(G.reps[0]), S2, X)))).any())
    k = (way, m, h1, nz, fix, r); c[k] += 1
    if kind == "uniserial" and r is None: names[k].append(U[i])
print("REL %s F_%d T' = %s search %s seed %d, all uniserials + %d random (%.0f s)" % (H.rel, H.NU["P"], H.TH, H.PL, H.seed, NR, time.time() - t0))
for k, v in sorted(c.items(), key=str): print("   %s m = %d, h1 = %d, fT'f: %s, class %s, return %s: %d%s" % (*k, v, "  uniserials %s" % names[k] if names[k] else ""))
