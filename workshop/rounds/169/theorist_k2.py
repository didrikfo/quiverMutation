"""Round 169 theorist: for every uniserial X (all rows of the table, pair case or not) with X not nu-periodic: is T'K ~ K for K = K_2(X) = cone(zeta_2)?  T' = nu^p'[-m].
Only X with dim Hom^0(T_2 X, X) = 1 are used, since there the nonzero map is zeta_2 up to scalar (zeta_2,X != 0 for X outside V_1).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/169/theorist_k2.py REL p1,q1 p2,q2 p',m list 0 [--seed s]"""
import sys, io, contextlib, collections
sys.path.insert(0, "workshop/rounds/169"); buf = io.StringIO()
with contextlib.redirect_stdout(buf): import theorist_half as H
c = collections.Counter()
for a in range(1, H.n + 1):
    for b in range(a, H.alg.U[a] + 1):
        X = H.mod((a, b)); T2X = H.T(X, H.T2)
        if H.iso(T2X, X) or H.iso(H.T(X, H.T1), X): c["periodic, skipped"] += 1; continue
        h = H.Hom0(T2X, X); f, g = H.homs(H.nupow(X, H.TH[0]), X), H.homs(X, H.nupow(X, H.TH[0])); s = (sum(f.values()), sum(g.values()))
        row = "b" if s == (1, 0) and H.TH[1] in f else "c" if s == (1, 0) else "d" if s == (0, 1) else "no pair case"
        if h.h != 1: c["row " + row, "dim Hom^0(T_2X,X) = %d, skipped" % h.h] += 1; continue
        K = H.cone(T2X, X, h.mats(h.reps[0])); c["row " + row, "T_1K ~ K: %s" % H.iso(H.T(K, H.T1), K), "T'K ~ K: %s" % H.iso(H.T(K, H.TH), K)] += 1
print("REL", H.rel, dict(c))
