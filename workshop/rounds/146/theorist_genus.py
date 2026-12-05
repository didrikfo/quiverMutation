"""Round 146 theorist: the two (x+1)-eigenlattice forms of the 223 plant (C|K, theorist_eiglat.out) are in ONE genus:
search an integer M with M^T A M = m^2 B, det M = +-m^3, for m coprime to 2*19 (then P = M/m is in GL_3(Z_p) for p = 2, 19,
and every other p is unimodular with equal det).  usage (repo root): .venv/bin/python workshop/rounds/146/theorist_genus.py"""
import itertools, numpy as np
A = np.array([[5, 4, 2], [4, 5, 2], [2, 2, 3]]); B = np.array([[4, 5, 0], [5, 11, 0], [0, 0, 1]])
assert round(np.linalg.det(A)) == 19 == round(np.linalg.det(B))
R = range(-12, 13); V = [np.array(v) for v in itertools.product(R, repeat=3)]
for m in (3, 5, 7, 9):
    cols = [[v for v in V if v @ A @ v == m * m * B[j, j]] for j in range(3)]
    hit = None
    for c0 in cols[0]:
        for c1 in cols[1]:
            if c0 @ A @ c1 != m * m * B[0, 1]: continue
            for c2 in cols[2]:
                if c0 @ A @ c2 == m * m * B[0, 2] and c1 @ A @ c2 == m * m * B[1, 2]:
                    M = np.array([c0, c1, c2]).T
                    if abs(round(np.linalg.det(M))) == m ** 3: hit = M; break
            if hit is not None: break
        if hit is not None: break
    print("m =", m, "found" if hit is not None else "none", "" if hit is None else hit.tolist(),
          "" if hit is None else ("check M^T A M == m^2 B: %s" % (hit.T @ A @ hit == m * m * B).all()))
    if hit is not None: break
