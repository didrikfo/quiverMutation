"""Round 163 theorist: finite certificate for the bounded offset of Lemma U (theorist.md, Theorem C), object by object.

For X (a simple) and two pairs (p1,q1), (p2,q2): take a map f : nu^{p1} X[-q1] -> X, C = cone(f), and look for an isomorphism
g : nu^{p2} C[-q2] -> C.  f and g are random elements of the full Hom space H^0 Hom(-, -) of complexes of projectives over F_P;
g is accepted only if cone(g) minimises to 0, so a YES is exact over F_P.  A NO is "terms differ" (the minimal complexes of
nu^{p2}C[-q2] and C differ: no iso for this f) or "no iso found" (same terms, this random g is not one).

usage (repo root): timeout 10m .venv/bin/python workshop/rounds/163/theorist_cert.py REL p1,q1 p2,q2 [--prime p] [--seed s] [--tries T] [--back]
        [--plant=zero (f := 0)] [--env K] [-v]
--back takes f : X -> nu^{p1} X[-q1] instead (Theorem C covers both directions).
--env K prints the constants proved by Theorem C, (c_lo, c_hi) with lo(nu^k X) >= -s_max k + c_lo, hi(nu^k X) <= -s_min k + c_hi
for all k >= 0 and all simples X, next to the true extremes for k <= K (which must lie inside).
"""
import sys, time, random
from fractions import Fraction as Fr
import numpy as np
src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0].split('\nif __name__ == "__main__":')[0]
NU = {}
exec(compile(src, "maverick_nu2", "exec"), NU)
Cx = NU["Cx"]; ok = NU["std_ok"]

def shift(X, q):
    """X[q]: degree k is X^{k+q}, differential times (-1)^q"""
    Y = Cx(); P = NU["P"]
    Y.T = {k - q: list(t) for k, t in X.T.items() if t}
    Y.D = {k - q: (X.mat(k) if q % 2 == 0 else (-X.mat(k)) % P) for k in X.degs()}
    return Y

def hom0(X, Z):
    """(basis of C^0 = prod Hom(X^t, Z^t), kernel of delta: C^0 -> C^1 as columns, dim H^0)"""
    P = NU["P"]
    B = lambda m: [(t, a, b) for t in X.degs() for a, s in enumerate(X.T[t]) for b, u in enumerate(Z.T.get(t + m, [])) if ok(s, u)]
    bs = {m: B(m) for m in (-1, 0, 1)}
    def delta(m):
        idx = {e: i for i, e in enumerate(bs[m + 1])}; M = np.zeros((len(bs[m + 1]), len(bs[m])), dtype=np.int64)
        for j, (t, a, b) in enumerate(bs[m]):
            if Z.T.get(t + m + 1):
                DZ = Z.mat(t + m)
                for c in np.nonzero(DZ[:, b])[0]:
                    i = idx.get((t, a, int(c)))
                    if i is not None: M[i, j] = (M[i, j] + DZ[c, b]) % P
            if X.T.get(t - 1):
                DX = X.mat(t - 1)
                for e in np.nonzero(DX[a, :])[0]:
                    i = idx.get((t - 1, int(e), b))
                    if i is not None: M[i, j] = (M[i, j] - (-1) ** m * DX[a, e]) % P
        return M
    K = NU["nullspace"](delta(0), len(bs[0])); Dm = delta(-1)
    return bs[0], K, K.shape[1] - (NU["rank"](Dm) if Dm.size else 0)

def pick(X, Z, rng, zero=False):
    """a random chain map X -> Z, as {t: matrix}, and dim Hom_D(X, Z)"""
    P = NU["P"]; b, K, h = hom0(X, Z)
    f = {t: np.zeros((len(Z.T.get(t, [])), len(X.T[t])), dtype=np.int64) for t in X.degs()}
    if K.shape[1] and not zero:
        v = NU["mulmod"](K, np.array([[rng.randrange(P)] for _ in range(K.shape[1])], dtype=np.int64))[:, 0]
        for (t, a, c), x in zip(b, v): f[t][c, a] = x
    return f, h

def cone(X, Z, f):
    P = NU["P"]; C = Cx(); xs, zs = X.degs(), Z.degs()
    for k in set(x - 1 for x in xs) | set(zs): C.T[k] = list(X.T.get(k + 1, [])) + list(Z.T.get(k, []))
    for k in C.degs():
        if not C.T.get(k + 1): continue
        x0, z0, x1, z1 = len(X.T.get(k + 1, [])), len(Z.T.get(k, [])), len(X.T.get(k + 2, [])), len(Z.T.get(k + 1, []))
        M = np.zeros((x1 + z1, x0 + z0), dtype=np.int64)
        if x0 and x1: M[:x1, :x0] = (-X.mat(k + 1)) % P
        if x0 and z1: M[x1:, :x0] = f[k + 1]
        if z0 and z1: M[x1:, x0:] = Z.mat(k)
        C.D[k] = M
    NU["check"](C)                                  # d^2 = 0 at every vertex: f is a chain map
    C = NU["minimise"](C); NU["check"](C); return C

def nupow(X, p):
    for _ in range(p):
        if not X.degs(): return X
        X = NU["nu"](X)
    return X

terms = lambda X: {k: sorted(X.T[k]) for k in X.degs()}

def test(X, pq1, pq2, rng, plant=None, back=False, tries=1):
    for _ in range(tries):
        r = test1(X, pq1, pq2, rng, plant, back)
        if r[0]: break
    return r

def rng_deg(X):
    ts = [t for (_, t) in NU["cohom"](X)]; return min(ts), max(ts)

def constants(X, C, pq1, pq2, back):
    """Theorem C's constants for one certified X (cone C with nu^{p2} C = C[q2])"""
    (p1, q1), (p2, q2) = pq1, pq2; s1, s2 = Fr(q1, p1), Fr(q2, p2); smax, smin = max(s1, s2), min(s1, s2); e = 0 if back else 1
    L, H, Y = [], [], X
    for r in range(p1):
        l, h = rng_deg(Y); L.append(l + smax * r); H.append(h + smin * r); Y = NU["nu"](Y)
    if C.degs():
        cl, ch, Y = [], [], C
        for m in range(p2):
            l, h = rng_deg(Y); cl.append(l + s2 * m); ch.append(h + s2 * m); Y = NU["nu"](Y)
        gap = abs(s1 - s2) * p1
        L.append(min(cl) + e + (gap if s1 < s2 else 0)); H.append(max(ch) + e - (gap if s1 > s2 else 0))
    return min(L), max(H)

def test1(X, pq1, pq2, rng, plant, back):
    (p1, q1), (p2, q2) = pq1, pq2
    W = shift(nupow(X, p1), -q1)
    if back: f, h = pick(X, W, rng, plant == "zero"); C = cone(X, W, f)
    else: f, h = pick(W, X, rng, plant == "zero"); C = cone(W, X, f)
    if not C.degs(): return True, h, C, "C = 0"
    Y = shift(nupow(C, p2), -q2)
    if terms(Y) != terms(C): return False, h, C, "terms differ"
    g, h2 = pick(Y, C, rng)
    if cone(Y, C, g).degs(): return False, h, C, "no iso found (dim Hom %d)" % h2
    return True, h, C, "nu^p2 C = C[q2], dim Hom %d" % h2

if __name__ == "__main__":
    a = sys.argv[1:]; seed = 1; plant = None; verb = "-v" in a
    if verb: a.remove("-v")
    back = "--back" in a; tries = 1; K = 0
    if back: a.remove("--back")
    for key in ("--prime", "--seed", "--tries", "--env"):
        if key in a:
            i = a.index(key); v = int(a[i + 1]); del a[i:i + 2]
            if key == "--prime": NU["P"] = v
            elif key == "--tries": tries = v
            elif key == "--env": K = v
            else: seed = v
    for x in list(a):
        if x.startswith("--plant="): plant = x[8:]; a.remove(x)
    rel = a[0]; pq = [tuple(map(int, x.split(","))) for x in a[1:3]]
    alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n; rng = random.Random(seed); t0 = time.time(); good = 0; bad = []; cs = []; obs = []
    for i in range(1, alg.n + 1):
        X = NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg))
        yes, h, C, why = test(X, pq[0], pq[1], rng, plant, back, tries)
        if K and yes:
            cs.append(constants(X, C, pq[0], pq[1], back)); sl = [Fr(q, p) for p, q in pq]; Y = X
            for k in range(K + 1):
                l, hh = rng_deg(Y); obs.append((l + max(sl) * k, hh + min(sl) * k)); Y = NU["nu"](Y)
        good += yes
        if not yes: bad.append(i)
        if verb: print("  S%-2d dim Hom(nu^p1 S[-q1], S) = %d  cone: %d summands, H-dim %d  %s  %s" % (i, h, sum(map(len, C.T.values())), sum(NU["cohom"](C).values()), "YES" if yes else "NO ", why), flush=True)
    print("REL %s n=%d F_%d f:(%d,%d) C:(%d,%d) %s plant=%s seed=%d: certificate at %d/%d simples%s  (%.0f s)" % (
        rel, alg.n, NU["P"], *pq[0], *pq[1], "X->nu^p1X" if back else "nu^p1X->X", plant, seed, good, alg.n, "" if not bad else "; fails at " + str(bad), time.time() - t0), flush=True)
    if K:
        lo, hi = min(c[0] for c in cs), max(c[1] for c in cs); ol, oh = min(o[0] for o in obs), max(o[1] for o in obs)
        print("  proved for all k >= 0: c_lo = %s, c_hi = %s | seen for k <= %d: %s, %s%s" % (lo, hi, K, ol, oh, "" if lo <= ol and oh <= hi else "   VIOLATED"))
