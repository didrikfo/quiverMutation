"""Round 169 theorist: the frozen half-period table (theorist_frozen.md), row by row, on uniserials and random non-uniserial objects with End^0 X = k.
Row a: X itself returns at (p1,q1) or (p2,q2); else b: ->X with m = the half-period shift, c: ->X other m, d: X->.  C = cone of the pair-case map.
Also, in row b, with T' = nu^p'[-m]: a_2 = Hom^*(T'^2 X, X); is f o T'f != 0 (T'f = any nonzero map T'^2 X -> T'X, since that Hom is 1-dimensional);
does cone(f o T'f) return at T_2; and, if dim Hom^0(T_2 X, X) = 1, whether K = K_2(X) satisfies T'K ~ K.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/169/theorist_half.py REL p1,q1 p2,q2 p',m list,of,p NRANDOM [--prime p] [--seed s] [--plant=zero]
  --plant=zero: f := 0 in the cone and in f o T'f (control: row b must then fail)"""
import sys, random, time, collections
A = sys.argv[1:]; plant = "--plant=zero" in A; A = [x for x in A if x != "--plant=zero"]
opt = lambda k, d: (lambda i: (int(A.pop(i + 1)), A.pop(i))[0])(A.index(k)) if k in A else d
prime, seed = opt("--prime", 0), opt("--seed", 1)
rel = A[0]; T1, T2, TH = [tuple(map(int, s.split(","))) for s in A[1:4]]; PL = list(map(int, A[4].split(","))); NR = int(A[5])
sys.path.insert(0, "workshop/rounds/167"); sys.argv = ["x", rel, A[1], A[2]] + (["--prime", str(prime)] if prime else [])
import theorist_natural as W
Z, NU, shift, cone, pick, nupow, terms, Hom0, mod, alg, n = W.Z, W.NU, W.shift, W.cone, W.pick, W.nupow, W.terms, W.Hom0, W.mod, W.alg, W.n
rng = random.Random(seed); t0 = time.time()
def homs(X, Y):
    d = {m: Z.hom0(X, shift(Y, m))[2] for m in range(min(Y.degs()) - max(X.degs()), max(Y.degs()) - min(X.degs()) + 1)}; return {m: h for m, h in d.items() if h}
def cls(X):
    v = [0] * (n + 1)
    for t in X.degs():
        for iv in X.T[t]: v[iv[0]] += (-1) ** (t % 2)
    return tuple(v)
def iso(X, Y): return terms(X) == terms(Y) and any(not cone(X, Y, pick(X, Y, rng)[0]).degs() for _ in range(3))
def T(X, pq): return shift(nupow(X, pq[0]), -pq[1])
def ret(C, L):
    """(first return (p,q), p with class fixed)"""
    if not C.degs(): return "C=0", ()
    Y, k, first, fix, c = C, 0, None, [], cls(C)
    for p in L:
        Y = nupow(Y, p - k); k = p
        if cls(Y) in (c, tuple(-x for x in c)): fix.append(p)
        q = min(C.degs()) - min(Y.degs())
        if first is None and iso(shift(Y, -q), C): first = (p, q)
    return first, tuple(fix)
def objects():
    U = [mod((a, b)) for a in range(1, n + 1) for b in range(a, alg.U[a] + 1)]
    for X in U: yield "uniserial", X
    got = 0; seen = set()
    while got < NR:
        X = rng.choice(U)
        for _ in range(rng.choice((1, 1, 2))):
            Y = rng.choice(U); H = homs(X, Y)
            if H: m = rng.choice(sorted(H)); X = cone(X, shift(Y, m), pick(X, shift(Y, m), rng)[0])
            if not X.degs(): break
        if not X.degs() or sum(len(v) for v in X.T.values()) > 40: continue
        X = shift(X, min(X.degs())); key = str(terms(X))
        if key in seen or len(NU["cohom"](X)) < 2 or Z.hom0(X, X)[2] != 1: continue
        seen.add(key); got += 1; yield "non-uniserial", X
tab = collections.Counter(); br = collections.Counter(); tot = collections.Counter(); bad = 0
for kind, X in objects():
    N = nupow(X, TH[0]); f, g = homs(N, X), homs(X, N); tot[kind] += 1
    if sorted((sum(f.values()), sum(g.values()))) != [0, 1]: continue
    (m, _), = (f or g).items(); S, Y = (shift(N, -m), X) if f else (X, shift(N, m)); q = m if f else -m
    fm = pick(S, Y, rng, zero=plant)[0]; C = cone(S, Y, fm); first, fix = ret(C, PL)
    ina = iso(T(X, T1), X) or iso(T(X, T2), X); row = "a" if ina else "d" if not f else "b" if q == TH[1] else "c"
    tab[row, kind, "->X" if f else "X->", q, first, fix] += 1
    if row == "b":
        S2 = T(S, TH); a2 = homs(S2, X); G = Hom0(S2, S); assert G.h == 1; Hh = Hom0(S2, X)
        fg = W.cp(fm, G.mats(G.reps[0]), S2, X); nz = bool(Hh.coord(Hh.vec(W.i64(fg))).any()); C2 = cone(S2, X, W.i64(fg)); r2 = ret(C2, [T2[0]])[0] == T2
        b = Hom0(T(X, T2), X); kt = "-"
        if b.h == 1: K = cone(T(X, T2), X, b.mats(b.reps[0])); kt = (iso(T(K, T1), K), iso(T(K, TH), K))
        br[kind, "End* %s" % homs(X, X), "a_2 = %s" % a2, "f.T'f != 0: %s" % nz, "cone(f.T'f) returns at T_2: %s" % r2, "Hom^0(T_2X,X) = %d; (T_1K~K, T'K~K) = %s" % (b.h, kt)] += 1
print("REL %s F_%d T_1 = %s T_2 = %s p' = %s search %s seed %d%s: objects %s (%.0f s)" % (rel, NU["P"], T1, T2, TH, PL, seed, " PLANT f = 0" if plant else "", dict(tot), time.time() - t0))
for k, v in sorted(tab.items(), key=str): print("   row %s %-13s %s m = %d, first return %s, class fixed at %s: %d" % (*k, v))
for k, v in sorted(br.items(), key=str): print("   row b detail: %s: %d" % (" | ".join(k), v))
