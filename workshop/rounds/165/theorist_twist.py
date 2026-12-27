"""Round 165 theorist: is nu^p1[-q1] the inverse twist along the exceptional cycle through a returning simple E?  (submission, Theorem T)
E_j = nu^j E, j = 0..p-1, nu^p E = E[q].  Checks (i) Hom^*(E_i, E_j) = k at j = i and j = i+1 only (exceptional p-cycle);
(ii) for every projective P_i:  V = cone( sum_j E_j (x) Hom^*(E_j, P_i) -> P_i )  satisfies nu^p1 V [-q1] ~ P_i.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_twist.py STRING(,-separated) E p1,q1   (F_32003)
E = i (the simple S_i), i-j (the uniserial [i, j]), or "all": every uniserial with nu^{p1-1} E = E[q1-1] is tried."""
import sys, random
A = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/165"); import theorist_scan as W; K = W.K
import numpy as np
rel, e, (p1, q1) = A[0].split(","), A[1], map(int, A[2].split(","))
al = K.A(rel); rng = random.Random(1)

def uni(x, y):
    """minimal projective resolution of the uniserial [x, y] (P_y -> [x, y] has kernel [l(y), x-1])"""
    T, D, k = {}, {}, 0
    while x <= y:
        T[k] = [y]
        if k < 0: D[k] = np.array([[1]], dtype=np.int64)
        x, y, k = min(v for v in range(1, y + 1) if al.ok[v, y]), x - 1, k - 1
    return T, D

def cplx(X, Z, m):
    """delta: C^m -> C^{m+1} of the Hom complex, with its basis (t, a, b)"""
    B = lambda m: [(t, a, b) for t in X[0] for a, x in enumerate(X[0][t]) for b, y in enumerate(Z[0].get(t + m, [])) if al.ok[x, y]]
    s, tt = B(m), {v: i for i, v in enumerate(B(m + 1))}; M = np.zeros((len(tt), len(s)), dtype=np.int64)
    for j, (t, a, b) in enumerate(s):
        if t + m + 1 in Z[0]:
            for c in np.nonzero(K.mat(Z, t + m)[:, b])[0]:
                if (t, a, int(c)) in tt: M[tt[t, a, int(c)], j] += K.mat(Z, t + m)[c, b]
        if t - 1 in X[0]:
            for d in np.nonzero(K.mat(X, t - 1)[a])[0]:
                if (t - 1, int(d), b) in tt: M[tt[t - 1, int(d), b], j] -= (-1) ** (m % 2) * K.mat(X, t - 1)[a, d]
    return s, M % K.p

def homs(X, Z):
    """{m: basis of H^m Hom(X, Z) as chain maps X -> Z[m], given as {t: matrix}}"""
    out = {}
    if not X[0] or not Z[0]: return out
    for m in range(min(Z[0]) - max(X[0]), max(Z[0]) - min(X[0]) + 1):
        s, M = cplx(X, Z, m)
        if not s: continue
        Kr = K.ker(M) if M.shape[0] else np.eye(len(s), dtype=np.int64); Im = cplx(X, Z, m - 1)[1]
        if Im.shape[1] == 0: Im = np.zeros((len(s), 0), dtype=np.int64)
        _, pv = K.rref(np.hstack([Im, Kr])); reps = [Kr[:, c - Im.shape[1]] for c in pv if c >= Im.shape[1]]
        for v in reps:
            f = {t: np.zeros((len(Z[0].get(t + m, [])), len(X[0][t])), dtype=np.int64) for t in X[0]}
            for (t, a, b), c in zip(s, v): f[t][b, a] = c
            out.setdefault(m, []).append(f)
    return out

def dsum(L):
    """direct sum of complexes, with the block order used below"""
    T = {}; 
    for X in L:
        for t in X[0]: T.setdefault(t, []); 
    for t in T: T[t] = [x for X in L for x in X[0].get(t, [])]
    D = {}
    for t in T:
        if t + 1 not in T: continue
        M = np.zeros((len(T[t + 1]), len(T[t])), dtype=np.int64); r = c = 0
        for X in L:
            m = K.mat(X, t); M[r:r + m.shape[0], c:c + m.shape[1]] = m; r += m.shape[0]; c += m.shape[1]
        D[t] = M
    return T, D

def run(x, y):
    S = uni(x, y); E = [S]; q = None
    while q is None:
        Y = K.nu(al, E[-1]); q = W.returns(al, S, Y, rng)
        if q is None: E.append(Y)
        if len(E) > 60: return None
    p = len(E); bad = 0
    for i in range(p):
        for j in range(p):
            bad += sum(len(v) for v in homs(E[i], E[j]).values()) != (1 if j in (i, (i + 1) % p) else 0)
    good = 0
    for i in range(1, al.n + 1):
        P = ({0: [i]}, {}); parts = []; maps = []
        for Ej in E:
            for m, L in homs(Ej, P).items():                 # Ej -> P[m], i.e. Ej[-m] -> P
                for f in L: parts.append(K.shift(Ej, -m)); maps.append({t + m: M for t, M in f.items()})
        V = P
        if parts:
            X = dsum(parts); f = {t: np.hstack([g[t] if t in g else np.zeros((len(P[0].get(t, [])), len(Y[0].get(t, []))), dtype=np.int64) for g, Y in zip(maps, parts)]) for t in X[0]}
            V = K.cone(al, X, P, f)
        good += W.returns(al, P, W.K.pw(al, V, p1), rng) == q1
    return "E = [%d,%d] returns (%d,%d); exceptional %d-cycle: %s (%d of %d Hom^* dims wrong); nu^%d T_E(P_i) = P_i[%d] at %d of %d projectives" % (x, y, p, q, p, not bad, bad, p * p, p1, q1, good, al.n)

print("REL", "".join(rel))
if e != "all":
    x, y = (e.split("-") * 2)[:2]; print("  ", run(int(x), int(y)))
else:
    c = 0
    for x in range(1, al.n + 1):
        for y in range(x, al.n + 1):
            if al.ok[x, y] and W.returns(al, uni(x, y), K.pw(al, uni(x, y), p1 - 1), rng) == q1 - 1: c += 1; print("  ", run(x, y), flush=True)
    print("   uniserials with nu^%d E = E[%d]: %d" % (p1 - 1, q1 - 1, c))
