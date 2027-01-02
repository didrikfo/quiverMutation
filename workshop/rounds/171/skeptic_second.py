"""Round 171 skeptic: the 'free' families of skeptic_family.py big on the second nu code (163/theorist_sk.py, the r163 referee's).  A random T P_i -> P_i at each i, T = nu^p[-q]: does
its cone return with the other pair?  The code works over A^op; RHom(-, A) turns T P_i -> P_i over A into the same kind of map over A^op, so the counts compare.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/skeptic_second.py REL p1,q1 p2,q2 DRAWS"""
import random, sys
sys.path.insert(0, "workshop/rounds/163"); a = sys.argv[1:]; sys.argv = ["x"]; import theorist_sk as K
al = K.A(a[0]); pq = [tuple(map(int, x.split(","))) for x in a[1:3]]; rng = random.Random(171)
for (p, q), (u, v) in (pq, pq[::-1]):
    for what in ("random map", "zero map"):
        good = [0] * al.n
        for _ in range(int(a[3]) if what[0] == "r" else 1):
            for i in range(1, al.n + 1):
                X = ({0: [i]}, {}); T = K.shift(K.pw(al, X, p), -q); f = K.hom(al, T, X, rng)
                if what[0] == "z": f = {t: M * 0 for t, M in f.items()}
                C = K.cone(al, T, X, f); good[i - 1] += (not C[0]) or bool(K.isiso(al, K.shift(K.pw(al, C, u), -v), C, rng))
        print("%s second code, p = %s: %s nu^%d P_i[-%d] -> P_i, returns with (%d,%d), by i: %s" % (a[0], K.p, what, p, q, u, v, good), flush=True)
