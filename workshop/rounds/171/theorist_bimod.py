"""Round 171 theorist: is T'K_2 ~ K_2 as BIMODULES?  T' = nu^p'[-m], T_2 = nu^p2[-q2], K_2 = cone(zeta_2: T_2 -> id) (theorist.md, Lemma H2).
Code of round 162 (experimentalist_twhh.py: minimal complexes of projective bimodules for the powers of nu^-1); it shares nothing with the nu code of r135.
 1. HH^q2(A, nu^-p2) must be 1-dimensional; z = a spanning chain map id -> nu^-p2[q2]  (= zeta_2 twisted by T_2^-1);  K = minimal model of cone(z), so K = K_2 T_2^-1[1].
 2. K' = nu^-p'[m] (x) K, minimal.  A random degree-0 chain map K -> K' is drawn.  Between minimal complexes it is an isomorphism iff, for each
    (degree, x, y), the scalar block between the terms P[x, y] is invertible (null-homotopic maps have zero blocks).
ISO = all blocks square and invertible: a proof, over F_p and its extensions.  NO = the terms of K and K' differ (proof), or singular blocks in 5 draws.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/theorist_bimod.py REL p2,q2 p',m [--prime p] [--plant=zero|sign]
  zero: z := 0;  sign: one coefficient of K's differential is changed before step 2 (must be caught by d^2 or give NO)"""
import sys, os, random, collections, time
A = sys.argv[1:]; t0 = time.time()
if "--prime" in A: i = A.index("--prime"); os.environ["TWP"] = A[i + 1]; del A[i:i + 2]
plant = next((A.pop(i)[8:] for i, x in enumerate(A) if x.startswith("--plant=")), None)
sys.path.insert(0, "workshop/rounds/162"); import experimentalist_twhh as H
P = H.P; rng = random.Random(171); rel = A[0]; (p2, q2), (ph, m) = [tuple(map(int, s.split(","))) for s in A[1:]]; L = H.alg(rel)
sh = lambda X, k: ([(g - k, x, y) for g, x, y in X[0]], [{t: c * (-1) ** (k % 2) % P for t, c in r.items()} for r in X[1]])

def solve(rows, ncols):
    """basis of {v : sum_j row[j] v[j] = 0 for all rows}, rows sparse; fully reduced elimination"""
    piv = {}
    for row in rows:
        row = {k: v % P for k, v in row.items() if v % P}
        for k in [k for k in row if k in piv]:
            f = row.get(k, 0)
            if f:
                for a, b in piv[k].items():
                    v = (row.get(a, 0) - f * b) % P
                    if v: row[a] = v
                    else: row.pop(a, None)
        if not row: continue
        k = min(row); iv = pow(row[k], -1, P); row = {a: b * iv % P for a, b in row.items()}
        for q in piv:
            f = piv[q].get(k, 0)
            if f:
                for a, b in row.items():
                    v = (piv[q].get(a, 0) - f * b) % P
                    if v: piv[q][a] = v
                    else: piv[q].pop(a, None)
        piv[k] = row
    out = []
    for j in range(ncols):
        if j not in piv: out.append({j: 1, **{k: -r[j] % P for k, r in piv.items() if j in r}})
    return out

def maps(X, Y, e=0):
    """degree-e pairs (s, t) with Hom(X_s, Y_t) = k"""
    by = collections.defaultdict(list)
    for t, (g, x, y) in enumerate(Y[0]): by[g].append((t, x, y))
    return [(s, t) for s, (g, a, b) in enumerate(X[0]) for t, x, y in by[g + e] if L.A[a][x] and L.A[y][b]]
def dmap(X, Y, B, sg):
    """for each basis map (s, t) of B the entries of d f - sg f d, as {(s', t'): c}"""
    back = collections.defaultdict(list)
    for s, r in enumerate(X[1]):
        for t, c in r.items(): back[t].append((s, c))
    ok = lambda s, t: L.A[X[0][s][1]][Y[0][t][1]] and L.A[Y[0][t][2]][X[0][s][2]]
    for s, t in B:
        o = collections.Counter()
        for u, c in Y[1][t].items():
            if ok(s, u): o[s, u] += c
        for u, c in back[s]:
            if ok(u, t): o[u, t] -= sg * c
        yield o
def cocycles(X, Y):
    B = maps(X, Y); rows = collections.defaultdict(dict)
    for j, o in enumerate(dmap(X, Y, B, 1)):
        for k, c in o.items():
            if c % P: rows[k][j] = c % P
    return B, solve(rows.values(), len(B))
def hdim(X, Y):
    B, Z = cocycles(X, Y); pos = {b: j for j, b in enumerate(B)}
    bd = [{pos[k]: c % P for k, c in o.items() if c % P} for o in dmap(X, Y, maps(X, Y, -1), -1)]; r = H.rank(bd); rep = None
    for z in Z:
        if H.rank(bd + [z]) > r: rep = z; break
    return B, len(Z) - r, rep
def cone(X, Y, B, z):
    n = len(X[0]); T = [(g - 1, x, y) for g, x, y in X[0]] + list(Y[0]); d = [{t: -c % P for t, c in r.items()} for r in X[1]] + [{t + n: c for t, c in r.items()} for r in Y[1]]
    for j, c in z.items(): s, t = B[j]; d[s][t + n] = c % P
    return H.minimise(L, T, d)

T, d = L.resolution(); I = ([(-g, x, y) for g, x, y in T], d); X = {m_: x for m_, x in H.powers(L, max(p2, ph))}
Y = sh(X[p2], q2); B, h, z = hdim(I, Y); print("REL %s F_%d  dim HH^%d(A, nu^-%d) = %d" % (rel, P, q2, p2, h), end="; "); assert h == 1
K = cone(I, Y, B, {} if plant == "zero" else z); ok = H.check_d2(L, *K)
if plant == "sign":
    s, t = rng.choice([(s, t) for s, r in enumerate(K[1]) for t in r]); K[1][s][t] = K[1][s][t] * 2 % P; ok = H.check_d2(L, *K)
K1 = sh(H.minimise(L, *H.tensor(L, X[ph], K)), m); a, b = collections.Counter(K[0]), collections.Counter(K1[0])
res = "NO (terms differ)"
if a == b:
    B, Z = cocycles(K, K1); res = "NO (singular in 5 draws)"
    for _ in range(5):
        f = collections.Counter()
        for v in Z:
            c = rng.randrange(P)
            for j, e in v.items(): f[j] = (f[j] + c * e) % P
        bl = collections.defaultdict(list)
        for s, k in enumerate(K[0]): bl[k].append({})
        ix = {k: {s: i for i, s in enumerate([s for s, q in enumerate(K[0]) if q == k])} for k in a}
        for j, c in f.items():
            s, t = B[j]
            if c and K[0][s] == K1[0][t]: bl[K[0][s]][ix[K[0][s]][s]][t] = c
        if all(H.rank(bl[k]) == a[k] for k in a): res = "ISO"; break
print("K: %d terms, d^2 = 0: %s; nu^-%d[%d] K: %s%s  (%.0f s)" % (len(K[0]), ok, ph, m, res, "   PLANT " + plant if plant else "", time.time() - t0))
