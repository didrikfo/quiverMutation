"""Round 171 theorist: which vectors a = (dim Hom^*(X, E_j))_j occur for exceptional X?  (theorist.md, Prop. H4: a counterexample to (H'2) gives an exceptional C
outside V_2 with a(C) = delta_m + delta_{m+1}.)  E_j = nu^j S_2.  Printed: in V_2 or not | sum a | for sum a = 2 the distance mod 11 of the two places, and for distance 1 deg(X -> E_{m+1}) - deg(X -> E_m) (0 for E_m itself and for the C of Prop. H4) | count.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/theorist_shapes.py REL NRANDOM [--prime p] [--seed s]"""
import sys, io, contextlib, collections, time
A = sys.argv; NR = int(A[2]); t0 = time.time(); sys.argv = ["x", A[1], "12,14", "11,13", "6,7", "11", "0"] + A[3:]
sys.path.insert(0, "workshop/rounds/169")
with contextlib.redirect_stdout(io.StringIO()): import theorist_half as H
H.NR = NR; H.rng.seed(H.seed); c = collections.Counter(); E = [H.mod((2, 2))]
for j in range(10): E.append(H.nupow(E[-1], 1))
for kind, X in H.objects():
    if H.homs(X, X) != {0: 1}: continue
    h = [H.homs(X, e) for e in E]; a = [sum(x.values()) for x in h]; I = [j for j in range(11) if a[j]]; d = None
    if sum(a) == 2: d = "twice at one place" if len(I) == 1 else "distance %d" % min(I[1] - I[0], 11 - I[1] + I[0])
    if d == "distance 1":                               # degree step from E_m to E_{m+1}; E_{j+11} = E_j[13]
        m, w = (I[0], I[1]) if I[1] - I[0] == 1 else (I[1], I[0]); d += ", degree step %d" % (min(h[w]) - min(h[m]) - 13 * (w < m))
    c["in V_2" if H.iso(H.T(X, H.T2), X) else "outside V_2", sum(a), d] += 1
print("REL %s F_%d seed %d, uniserials + %d random (%.0f s)" % (H.rel, H.NU["P"], H.seed, NR, time.time() - t0))
for k, v in sorted(c.items(), key=str): print("  ", *k, ":", v)
