"""Round 169 theorist: is f o T'f a multiple of zeta_X?  Tested at the projectives X = P_i that are row-b pair cases, with the natural family zeta: T_1 -> id of rounds/167/theorist_natural.py.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/169/theorist_zeta.py REL p1,q1 p2,q2 p',m"""
import sys, collections
import numpy as np
A = sys.argv[1:]; T1, TH = [tuple(map(int, A[i].split(","))) for i in (1, 3)]
sys.path.insert(0, "workshop/rounds/167"); sys.argv = ["x"] + A[:3]
import theorist_natural as W
keep = []; old = W.cone; W.cone = lambda X, Y, f: keep.append((X, Y, f)) or X     # natural() ends with cone(T_1 P_i, P_i, zeta_i), i = 1..n
W.natural(*T1); W.cone = old; c = collections.Counter(); assert len(keep) == W.n
for F, X, z in keep:
    S = W.shift(W.nupow(X, TH[0]), -TH[1]); f = W.Hom0(S, X); tot = sum(W.dimh(S, X, m) + W.dimh(X, S, m) for m in range(-12, 13))
    if tot != 1 or f.h != 1: c["not row b"] += 1; continue
    g, h = W.Hom0(F, S), W.Hom0(F, X); assert g.h == 1                             # g = T'f up to a scalar
    u = h.coord(h.vec(W.i64(W.cp(f.mats(f.reps[0]), g.mats(g.reps[0]), F, X)))); v = h.coord(h.vec(z)); c["dim Hom^0(T_1X,X) = %d, zeta_X != 0: %s, f.T'f != 0: %s, rank of (zeta_X, f.T'f) = %d" % (h.h, v.any(), u.any(), W.NU["rank"](np.array([u, v])))] += 1
print("REL %s F_%d T_1 = %s T' = %s: projectives: %s" % (W.rel, W.NU["P"], T1, TH, dict(c)))
