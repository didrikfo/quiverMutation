"""Round 165 theorist: towers of cones (submission, Theorem C').  X_0 = S, X_{i+1} = cone of a random map T X_i -> X_i or X_i -> T X_i, T = nu^p[-q] from
a given list; stop when nu^p X_i ~ X_i[q] for a listed pair (or X_i = 0).  Shortest tower of depth <= D, breadth first.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_tower.py LISTFILE-or-STRING(,-sep) p,q p,q [...] [-D 3] [-n MAXALG]"""
import sys, os, random, collections, time
A = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/165"); import theorist_scan as W; K = W.K
def opt(k, d):
    if k in A: j = A.index(k); v = int(A[j + 1]); del A[j:j + 2]; return v
    return d
D, N = opt("-D", 3), opt("-n", 10 ** 9)
rels = [l.split()[0] for l in open(A[0])][:N] if os.path.exists(A[0]) else [A[0]]
PQ = [tuple(map(int, x.split(","))) for x in A[1:]]; rng = random.Random(1); tot = collections.Counter(); t0 = time.time()
for rel in rels:
    al = K.A(rel.split(",")); depth = {}; how = {}
    done = lambda X: next((pq for pq in PQ if not X[0] or W.returns(al, X, K.pw(al, X, pq[0]), rng) == pq[1]), None)
    for i in range(1, al.n + 1):
        lev = [((), K.simple(al, i))]
        for d in range(D + 1):
            hit = next(((w, done(X)) for w, X in lev if done(X)), None)
            if hit or d == D: break
            new = []
            for w, X in lev:
                for p, q in PQ:
                    T = K.shift(K.pw(al, X, p), -q)
                    for dr in ("->", "<-"):
                        f = K.hom(al, T, X, rng) if dr == "->" else K.hom(al, X, T, rng)
                        if any(M.any() for M in f.values()):
                            C = K.cone(al, T, X, f) if dr == "->" else K.cone(al, X, T, f); new.append((w + (((p, q), dr),), C))
            lev = sorted(new, key=lambda t: W.size(t[1]))
        depth[i] = len(hit[0]) if hit else None; how[i] = hit
    c = collections.Counter(depth.values()); tot.update(c)
    big = next((h for i, h in how.items() if h and len(h[0]) == max(x or 0 for x in depth.values())), None)
    print("%s towers: depth -> simples %s; e.g. %s" % (rel.replace(",", ""), dict(sorted(c.items(), key=str)), big), flush=True)
print("total", dict(tot), "%.0f s" % (time.time() - t0))
