"""Round 166 scholar: Huisgen-Zimmermann-Saorin Cor 9 read contrapositively.  X exceptional, F = nu^p[-q]: if the minimal projective terms of the
F^j X, j >= 0, are bounded, then some F^m X ~ X.  So an exceptional X that never returns must have UNBOUNDED terms along nu^k.
Prints, per simple S_i: dim End^*(S_i) by degree (rigid / exceptional?), first return k <= K (if any), and the total number of projective
summands of nu^k S_i as max over successive windows of length K/4 (returning simples: constant; a non-returning rigid one must grow).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/166/scholar_terms.py REL K        F_32003, engine rounds/163/theorist_sk.py"""
import importlib.util
import random
import sys

rel, K = sys.argv[1], int(sys.argv[2])
sys.argv = ["x"]
sp = importlib.util.spec_from_file_location("sk", "workshop/rounds/163/theorist_sk.py")
sk = importlib.util.module_from_spec(sp)
sp.loader.exec_module(sk)
al, rng = sk.A(rel), random.Random(1)
grow = ret = 0
for i in range(1, al.n + 1):
    S = X = sk.simple(al, i)
    # Hom(P_i, S_i) only: dim Hom(S_i, S_i[t]) = multiplicity of P_i in degree -t of the minimal projective complex of S_i
    ends = {-k: t.count(i) for k, t in S[0].items() if t.count(i)}
    size, first = [], None
    for k in range(1, K + 1):
        X = sk.nu(al, X)
        size.append(sum(len(t) for t in X[0].values()))
        if first is None and size[-1] == sum(len(t) for t in S[0].values()):
            q = min(S[0]) - min(X[0])
            if sk.isiso(al, sk.shift(X, -q), S, rng):
                first = (k, q)
    w = K // 4
    m = [max(size[a * w:(a + 1) * w]) for a in range(4)]
    ret += first is not None
    grow += first is None and m[0] < m[1] < m[2] < m[3]
    print("S%-2d End^* %s | first return %s | max terms per quarter %s" % (i, ends, first, m))
print("%s K = %d: %d of %d return; of the other %d, %d grow strictly over the four quarters" % (rel, K, ret, al.n, al.n - ret, grow))
