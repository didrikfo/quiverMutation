"""Round 166 theorist: is step (R) a formal statement?  (R): X exceptional, T = nu^p1[-q1], Hom^*(TX, X) = k in degree 0, Hom^*(X, TX) = 0 (or the
mirror), C = cone of the nonzero map, some p2 with [nu^p2 C] = +-[C]  ==>  nu^p2 C ~ C[q2].
Tested at every uniserial X = [x, y] with End^* X = k that does not itself return, every p1 <= PMAX, at LNAs with Phi of finite order.  The return of C is
searched for every p <= PCAP * (K0 period of [C] up to sign); the engine is theorist_sk.py (round 163, F_32003).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/166/theorist_rtest.py LIST OUT [--sample N --seed s] [--shard i/m] [--pcap 3] [--cap 540] [--per]
   --per: only p1 = the half period of a maximal cyclotomic index of Phi, or twice it (the T's of the round 165 scan; 'inper' counts the cones whose K0 period, or its double, is again such a number: hypothesis (R')); X counts as not returning if it does not by the largest such p.
   LIST = output of rounds/165/theorist_k0sel.py.  One JSON line per algebra: counts, and every pair-case map whose cone does not return."""
import sys, json, random, time
A0 = sys.argv[:]; sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/165"); import theorist_scan as W; K = W.K
import numpy as np
a = A0[1:]
def opt(k, d):
    if k in a: j = a.index(k); v = a[j + 1]; del a[j:j + 2]; return v
    return d
N, seed, shard, pcap, cap = int(opt("--sample", 0)), int(opt("--seed", 1)), opt("--shard", "0/1"), int(opt("--pcap", 3)), float(opt("--cap", 540)); PER = "--per" in a

def uni(al, x, y):
    T, D, k = {}, {}, 0
    while x <= y:
        T[k] = [y]
        if k < 0: D[k] = np.array([[1]], dtype=np.int64)
        x, y, k = min(v for v in range(1, y + 1) if al.ok[v, y]), x - 1, k - 1
    return T, D

def dimhom(al, X, Z):
    """{m: dim Hom(X, Z[m])}, by ranks"""
    lo, hi = min(Z[0]) - max(X[0]), max(Z[0]) - min(X[0]); B = {}; rk = {}
    for m in range(lo - 1, hi + 2): B[m] = {v: i for i, v in enumerate((t, i, j) for t in X[0] for i, x in enumerate(X[0][t]) for j, y in enumerate(Z[0].get(t + m, [])) if al.ok[x, y])}
    for m in range(lo - 1, hi + 1):
        M = np.zeros((len(B[m + 1]), len(B[m])), dtype=np.int64)
        for (t, i, j), c in B[m].items():
            if t + m + 1 in Z[0]:
                for r in np.nonzero(K.mat(Z, t + m)[:, j])[0]:
                    e = B[m + 1].get((t, i, int(r)))
                    if e is not None: M[e, c] += K.mat(Z, t + m)[r, j]
            if t - 1 in X[0]:
                for r in np.nonzero(K.mat(X, t - 1)[i])[0]:
                    e = B[m + 1].get((t - 1, int(r), j))
                    if e is not None: M[e, c] -= (-1) ** (m % 2) * K.mat(X, t - 1)[i, r]
        rk[m] = len(K.rref(M % K.p)[1]) if M.size else 0
    return {m: d for m in range(lo, hi + 1) if (d := len(B[m]) - rk.get(m, 0) - rk.get(m - 1, 0))}

def ret(al, X, top, rng):
    """first p <= top with nu^p X ~ X[q]; 'big' if the complexes outgrow 400 terms"""
    Y = X
    for p in range(1, top + 1):
        Y = K.nu(al, Y)
        if W.size(Y) > 400: return "big"
        q = W.returns(al, X, Y, rng)
        if q is not None: return p, q
    return None

def one(rel, L, rng, ix):
    al = K.A([str(c) for c in rel]); n = al.n; NM = np.array([W.cls(K.nu(al, ({0: [i]}, {})), n) for i in range(1, n + 1)], dtype=object).T
    def per(X):
        c = np.array(W.cls(X, n), dtype=object); v = c
        for p in range(1, 2 * L + 1):
            v = NM.dot(v)
            if (v == c).all() or (v == -c).all(): return p
    r = dict(rel="".join(map(str, rel)), uni=0, exc=0, nonret=0, pair=0, back=0, big=0, redraw=0, inper=0, inper_back=0, fail=[]); ps = sorted({m * W.halfperiod(int(i)) for i in ix.split(",") for m in (1, 2)})
    for x in range(1, n + 1):
        for y in range(x, n + 1):
            if not al.ok[x, y]: continue
            X = uni(al, x, y); r["uni"] += 1
            if dimhom(al, X, X) != {0: 1}: continue
            r["exc"] += 1; P = per(X)
            if ret(al, X, max(ps) if PER else pcap * P, rng): continue
            r["nonret"] += 1; Y = X
            for p1 in range(1, (max(ps) if PER else P) + 1):
                Y = K.nu(al, Y)
                if PER and p1 not in ps: continue
                h = dimhom(al, Y, X); g = dimhom(al, X, Y)
                if (sum(h.values()), sum(g.values())) not in ((1, 0), (0, 1)): continue
                if h: q1 = next(iter(h)); T = K.shift(Y, -q1) if dimhom(al, K.shift(Y, -q1), X) == {0: 1} else K.shift(Y, q1); d = "->X"
                else: q1 = next(iter(g)); T = K.shift(Y, q1); d = "X->"
                for draw in range(3):                       # a random f is null-homotopic with probability 1/32003: the cone is then T X[1] + X, not exceptional
                    C = K.cone(al, T, X, K.hom(al, T, X, rng)) if h else K.cone(al, X, T, K.hom(al, X, T, rng))
                    if dimhom(al, C, C) == {0: 1}: break
                    r["redraw"] += 1
                else: raise AssertionError("cone not exceptional three times")
                Q = per(C); z = ret(al, C, pcap * Q, rng); r["pair"] += 1; ok2 = Q in ps or 2 * Q in ps; r["inper"] += ok2; r["inper_back"] += ok2 and z not in (None, "big")
                if z == "big": r["big"] += 1
                if z is None or z == "big": r["fail"].append((x, y, p1, d, "K0 period %d" % Q, z))
                else: r["back"] += 1
    return r

if __name__ == "__main__":
    lines = [l.split() for l in open(a[0])]
    if N: lines = random.Random(seed).sample(lines, min(N, len(lines)))
    s, m = map(int, shard.split("/")); lines = lines[s::m]; rng = random.Random(seed + s); t0 = time.time(); tot = dict.fromkeys(("uni", "exc", "nonret", "pair", "back", "big", "redraw", "inper", "inper_back"), 0); done = bad = 0
    with open(a[1], "w") as f:
        for rel, ix, L in lines:
            if time.time() - t0 > cap: break
            r = one(tuple(map(int, rel.split(","))), int(L), rng, ix); r["idx"] = ix; f.write(json.dumps(r) + "\n"); f.flush(); done += 1; bad += bool(r["fail"])
            for k in tot: tot[k] += r[k]
    print("%s shard %s: %d of %d algebras, %s, algebras with a failure: %d, %.0f s" % (a[0].split("/")[-1], shard, done, len(lines), tot, bad, time.time() - t0))
