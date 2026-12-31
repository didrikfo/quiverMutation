"""Round 169 theorist: for row-b objects, Hom^*(X, T_2 X), Hom^*(T'X, T_2 X) and whether T'K_2(X) ~ K_2(X): the hypotheses of Proposition P (theorist.md).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/169/theorist_prop.py REL p1,q1 p2,q2 p',m list NRANDOM [--seed s]"""
import sys, io, contextlib, collections
sys.path.insert(0, "workshop/rounds/169")
with contextlib.redirect_stdout(io.StringIO()): import theorist_half as H
c = collections.Counter()
for kind, X in H.objects():
    N = H.nupow(X, H.TH[0]); f, g = H.homs(N, X), H.homs(X, N)
    if sum(f.values()) != 1 or g or H.TH[1] not in f: continue
    T2X = H.T(X, H.T2); h = H.Hom0(T2X, X); a, b = H.homs(X, T2X), H.homs(H.T(X, H.TH), T2X); k = None
    if h.h == 1: K = H.cone(T2X, X, h.mats(h.reps[0])); k = H.iso(H.T(K, H.TH), K)
    c["Hom*(X,T_2X) = %s, Hom*(T'X,T_2X) = %s, T'K ~ K: %s => P %s" % (a, b, k, "applies" if not a and 0 not in b and k else "does not apply")] += 1
print("REL", H.rel, dict(c))
