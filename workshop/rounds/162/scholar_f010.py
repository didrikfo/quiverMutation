"""Round 162 scholar: columns m = -1, -2, ... of the Serre-Hochschild plane on LNAs REL ... (default: the n = 9 F-010 key group,
3060000 in one derived class, 3304000 and 2400230 in the other, E-306).
usage (repo root): timeout 9m .venv/bin/python workshop/rounds/162/scholar_f010.py S [REL ...]"""
import sys, time
import numpy as np
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
S, RELS = int(sys.argv[1]), sys.argv[2:] or ["3060000", "3304000", "2400230"]
src = open("workshop/rounds/162/scholar_plane.py").read().split("\nnmax, S = ")[0]
exec(compile(src, "scholar_plane", "exec"))
def ends(rel):
    r = [int(c) for c in rel]; n = len(r) + 2
    return tuple(min([n] + [j + r[j - 1] - 1 for j in range(i, n - 1) if r[j - 1]]) - 1 for i in range(1, n + 1))
for s in range(1, S + 1):
    for rel in RELS:
        M = ends(rel); n = len(M); t = time.time()
        C = np.array([[1 if i <= j <= M[i] else 0 for j in range(n)] for i in range(n)], dtype=np.int64)
        T = np.rint(np.linalg.inv(C.astype(float))).astype(np.int64).T @ C
        if s == 1:
            D = smith_normal_form(Matrix((C + C.T).tolist()), domain=ZZ)
            print("%s traces %s SNF(C + C^T) %s" % (rel, [int(np.trace(np.linalg.matrix_power(T, k))) for k in range(1, n + 1)], sorted(abs(int(D[i, i])) for i in range(n))))
        print("  m=%d %s column %s (%.0f s)" % (1 - s, rel, column(M, s), time.time() - t), flush=True)
