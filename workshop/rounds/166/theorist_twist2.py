"""Round 166 theorist: Theorem T's hypothesis (round 165) on a second nu code.
Engine: maverick_nu2.py of round 135 (module-level projective replacement, P = 2^31 - 1; its nu asserts d^2 = 0 and the cohomology of nu X) with
hom/cone of round 163's theorist_cert.py.  Nothing of theorist_sk.py, theorist_twist.py or theorist_scan.py is imported.
Differences in method from round 165: Hom^* dimensions by ranks; the evaluation map is assembled degree by degree here; "~" is accepted only if the cone of a
map minimises to 0 (round 165: invertible diagonal blocks); and T_E(P_i) is compared with nu^{-1}-free data: nu^p1 T_E(P_i) ~ P_i[q1].
Extra check (--serre): Serre duality dim H^t(X, P_j) = dim H^-t(nu X)_j at every nu applied to a term of the cycle.
Also --chi: [T_E(P_i)] is computed in K0 from chi(E_j, P_i) alone and compared with the class of the complex (catches a wrong evaluation cone).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/166/theorist_twist2.py REL x-y p1,q1 [--prime p] [--serre] [--plant=drop|zero]
  drop: leave E_0 out of the evaluation; zero: replace the evaluation map by 0 (both must say NO)"""
import sys, random, time
import numpy as np
A = sys.argv[1:]; sys.path.insert(0, "workshop/rounds/163"); sys.argv = ["x"]; import theorist_cert as Z
NU, Cx, ok, shift, cone, pick, nupow, terms = Z.NU, Z.Cx, Z.ok, Z.shift, Z.cone, Z.pick, Z.nupow, Z.terms
if "--prime" in A: i = A.index("--prime"); NU["P"] = int(A[i + 1]); del A[i:i + 2]
serre = "--serre" in A; plant = next((x[8:] for x in A if x.startswith("--plant=")), None); A = [x for x in A if not x.startswith("--")]
rel, e, (p1, q1) = A[0], tuple(map(int, A[1].split("-"))), map(int, A[2].split(","))
alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = n = alg.n; rng = random.Random(166); P = NU["P"]; t0 = time.time()
mod = lambda iv: NU["minimise"](NU["replace"](NU["stalk"](iv), alg))

def iso(X, Y):
    """X ~ Y in D^b: same minimal terms and a random chain map with contractible cone"""
    return terms(X) == terms(Y) and any(not cone(X, Y, pick(X, Y, rng)[0]).degs() for _ in range(3))

def shiftof(X, Y):
    """q with Y ~ X[q], or None"""
    if not X.degs() or not Y.degs(): return None
    q = min(X.degs()) - min(Y.degs()); return q if iso(shift(X, q), Y) else None

def homstar(X, Y):
    """{m: chain maps X -> Y[m] that are a basis of Hom(X, Y[m])}"""
    out = {}
    for m in range(min(Y.degs()) - max(X.degs()), max(Y.degs()) - min(X.degs()) + 1):
        W = shift(Y, m); b, Kr, h = Z.hom0(X, W)
        if not h: continue
        # boundaries: images of degree -1 maps s: X^t -> W^{t-1}, s -> d s + s d
        pos = {x: i for i, x in enumerate(b)}; B = []
        for t in X.degs():
            for a, s in enumerate(X.T[t]):
                for c, u in enumerate(W.T.get(t - 1, [])):
                    if not ok(s, u): continue
                    v = np.zeros(len(b), dtype=np.int64)
                    if W.T.get(t):
                        for r in np.nonzero(W.mat(t - 1)[:, c])[0]:
                            if (t, a, int(r)) in pos: v[pos[t, a, int(r)]] += W.mat(t - 1)[r, c]
                    if X.T.get(t - 1):
                        for r in np.nonzero(X.mat(t - 1)[a])[0]:
                            if (t - 1, int(r), c) in pos: v[pos[t - 1, int(r), c]] += X.mat(t - 1)[a, r]
                    B.append(v % P)
        B = np.array(B, dtype=np.int64).T if B else np.zeros((len(b), 0), dtype=np.int64)
        reps = NU["extend"](B, Kr); assert len(reps) == h, "two counts of dim Hom differ"
        for v in reps:
            f = {t: np.zeros((len(W.T.get(t, [])), len(X.T[t])), dtype=np.int64) for t in X.degs()}
            for (t, a, c), x in zip(b, v): f[t][c, a] = x
            out.setdefault(m, []).append(f)
    return out

def direct(L):
    S = Cx(); ts = {t for X in L for t in X.degs()}
    for t in ts: S.T[t] = [x for X in L for x in X.T.get(t, [])]
    for t in ts:
        if t + 1 in ts:
            M = np.zeros((len(S.T[t + 1]), len(S.T[t])), dtype=np.int64); r = c = 0
            for X in L:
                m = X.mat(t); M[r:r + m.shape[0], c:c + m.shape[1]] = m; r += m.shape[0]; c += m.shape[1]
            S.D[t] = M
    return S

def cls(X):
    v = [0] * (n + 1)
    for t in X.degs():
        for iv in X.T[t]: v[iv[0]] += (-1) ** (t % 2)
    return v[1:]

E = [mod(e)]
while True:
    Y = NU["nu"](E[-1])
    if serre: NU["serre_check"](E[-1], Y)
    q = shiftof(E[0], Y)
    if q is not None: break
    E.append(Y); assert len(E) < 61, "E does not return"
p = len(E); dims = [[sum(map(len, homstar(X, Y).values())) for Y in E] for X in E]
wrong = sum(dims[i][j] != (1 if j in (i, (i + 1) % p) else 0) for i in range(p) for j in range(p)); good = k0 = 0
for i in range(1, n + 1):
    X = mod(alg.proj(i)); parts, maps, want = [], [], np.array(cls(X))
    for j, Ej in enumerate(E):
        if plant == "drop" and j == 0: continue
        for m, L in homstar(Ej, X).items():
            for f in L: parts.append(shift(Ej, -m)); maps.append({t + m: M for t, M in f.items()}); want = want - (-1) ** (m % 2) * np.array(cls(Ej))
    V = X
    if parts:
        D = direct(parts); f = {t: np.hstack([g.get(t, np.zeros((len(X.T.get(t, [])), len(Y.T.get(t, []))), dtype=np.int64)) for g, Y in zip(maps, parts)]) for t in D.degs()}
        if plant == "zero": f = {t: 0 * M for t, M in f.items()}
        V = cone(D, X, f)
    k0 += list(want) == cls(V); good += bool(V.degs()) and shiftof(X, nupow(V, p1)) == q1
print("REL %s F_%d E=[%d,%d] returns (%d,%d): exceptional %d-cycle %s (%d of %d Hom^* dims wrong); K0 class of T_E(P_i) right at %d; nu^%d T_E(P_i) ~ P_i[%d] at %d of %d%s%s  (%.0f s)" % (
    rel, P, *e, p, q, p, not wrong, wrong, p * p, k0, p1, q1, good, n, "; Serre duality ok" if serre else "", "; plant=" + plant if plant else "", time.time() - t0), flush=True)
