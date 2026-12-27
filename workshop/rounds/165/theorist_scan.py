"""Round 165 theorist: blind scan for the Theorem C certificate, both directions, on LNAs with Phi of finite order.

For each algebra: K0 pairs from the maximal cyclotomic indices of Phi (nothing about slopes is put in); the orbit nu^k S of every simple; for a
simple that does not return, every map T S -> S and S -> T S with T = nu^p1[-q1], p1 in {K0 period, twice it}, q1 every degree with a nonzero
Hom; the cone C, and whether nu^p2 C ~ C[q2] for the other K0 period (or twice it).
Hom^*(T S_i, S_i) and Hom^*(S_i, T S_i) = D Hom^*(T S_i, nu S_i) are read off as multiplicities of P_i in nu^p1 S_i and nu^{p1-1} S_i.
Engine: theorist_sk.py of round 163 (F_32003, the referee's nu code).  Random f, drawn twice (revision; the r165 first submission drew it once); a NO is a NO for the f tried.

usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_scan.py LIST OUT [--sample N --seed s] [--shard i/m] [--cap SECONDS]
       LIST = output of theorist_k0sel.py;  [--multi] keep only >= 2 maximal indices, [--one] only 1.  One JSON line per algebra.
       .venv/bin/python workshop/rounds/165/theorist_scan.py --one-alg STRING(,-separated) i,j L"""
import sys, os, json, math, random, time
A0 = sys.argv[:]; sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/163"); import theorist_sk as K; sys.argv = A0
import numpy as np

def halfperiod(i): return i if i % 2 else i // 2      # least p with zeta_i^p = +-1

def mult(X, i): return {-k: t.count(i) for k, t in X[0].items() if i in t}        # t -> dim Hom(X, S_i[t]), X minimal

def size(X): return sum(map(len, X[0].values()))

def returns(al, X, Y, rng):
    """q with Y ~ X[q], or None"""
    if not X[0] or not Y[0]: return 0 if not X[0] and not Y[0] else None
    q = min(X[0]) - min(Y[0]); Z = K.shift(Y, -q)
    if any(sorted(Z[0].get(k, [])) != sorted(t) for k, t in X[0].items()): return None
    return q if any(K.isiso(al, Z, X, rng) for _ in range(3)) else None      # 3 tries: one random map is singular with probability ~ size/32003

def cls(X, n):
    v = [0] * (n + 1)
    for k, t in X[0].items():
        for i in t: v[i] += (-1) ** (k % 2)
    return v[1:]

def analyse(rel, idx, L, rng, first=False, maxsize=4000):
    al = K.A([str(c) for c in rel]); n = al.n; ps = sorted({halfperiod(i) for i in idx}); per = sorted({m * p for p in ps for m in (1, 2)}); top = max(per)
    N = np.array([cls(K.nu(al, ({0: [i]}, {})), n) for i in range(1, n + 1)], dtype=object).T      # nu on K0, basis [P_i]
    res = dict(rel="".join(map(str, rel)), idx=idx, periodic={}, simples={})
    for i in range(1, n + 1):
        S = K.simple(al, i); O = [S]; ret = None
        for k in range(1, (L if len(idx) == 1 else top) + 1):
            O.append(K.nu(al, O[-1]))
            if size(O[-1]) > maxsize: res["big"] = i; return res
            q = returns(al, S, O[-1], rng)
            if q is not None: ret = (k, q); break
        if ret: res["periodic"][i] = ret; continue
        if len(idx) == 1: res["simples"][i] = None; continue
        rows = []
        for p1 in per:
            if first and any(r['cone'] for r in rows): break
            to = mult(O[p1], i); fr = mult(O[p1 - 1], i)          # Hom(nu^p1 S, S[t]);  Hom(S, nu^p1 S[-t]) = D Hom(nu^{p1-1} S, S[t])
            for q1 in sorted(set(to) | set(fr)):
                T = K.shift(O[p1], -q1)
                a = {t - q1: m for t, m in to.items()}; b = {q1 - t: m for t, m in fr.items()}
                for d, h in (("->S", a.get(0, 0)), ("S->", b.get(0, 0))):
                    if not h: continue
                    C = K.cone(al, T, S, K.hom(al, T, S, rng)) if d == "->S" else K.cone(al, S, T, K.hom(al, S, T, rng))
                    c = np.array(cls(C, n), dtype=object); Y = C; j = 0; hit = None; v = c; fix = []
                    for p2 in range(1, top + 1):
                        v = N.dot(v)
                        if p2 in per and ((v == c).all() or (v == -c).all()): fix.append(p2)
                    pair = (sum(a.values()), sum(b.values())) in ((1, 0), (0, 1))
                    for draw in range(2):                                 # second draw of f if the first cone does not return: a random f is null-homotopic with probability ~ 1/32003
                        if hit or not fix: break
                        if draw:
                            C = K.cone(al, T, S, K.hom(al, T, S, rng)) if d == "->S" else K.cone(al, S, T, K.hom(al, S, T, rng)); Y = C; j = 0
                        for p2 in fix:
                            while j < p2 and size(Y) <= maxsize: Y = K.nu(al, Y); j += 1
                            if size(Y) > maxsize: break
                            q2 = returns(al, C, Y, rng)
                            if q2 is not None: hit = (p2, q2); break
                    rows.append(dict(p1=p1, q1=q1, dir=d, h=h, a=a, b=b, pair=pair, k0=fix[:1], cone=hit))
        res["simples"][i] = rows
    return res

if __name__ == "__main__":
    a = sys.argv[1:]
    def opt(k, d):
        if k in a: j = a.index(k); v = a[j + 1]; del a[j:j + 2]; return v
        return d
    if a[0] == "--one-alg":
        r = analyse(tuple(map(int, a[1].split(","))), list(map(int, a[2].split(","))), int(a[3]), random.Random(1)); print(json.dumps(r, indent=None)); sys.exit()
    N, seed, shard, cap = int(opt("--sample", 0)), int(opt("--seed", 1)), opt("--shard", "0/1"), float(opt("--cap", 570))
    first = "--first" in a          # stop at the first p1 that certifies the simple
    lines = [l.split() for l in open(a[0])]
    if "--multi" in a: lines = [l for l in lines if "," in l[1]]
    if "--one" in a: lines = [l for l in lines if "," not in l[1]]
    if N: lines = random.Random(seed).sample(lines, min(N, len(lines)))
    s, m = map(int, shard.split("/")); lines = lines[s::m]; t0 = time.time(); rng = random.Random(seed + s); done = 0
    with open(a[1], "w") as f:
        for rel, ix, L in lines:
            if time.time() - t0 > cap: break
            f.write(json.dumps(analyse(tuple(map(int, rel.split(","))), list(map(int, ix.split(","))), int(L), rng, first)) + "\n"); f.flush(); done += 1
    print("%s shard %s: %d of %d done, %.0f s" % (a[0], shard, done, len(lines), time.time() - t0))
