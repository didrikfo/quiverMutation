"""Round 171 theorist: row b at p' = 6 of N_14(4), N_14(6), against Theorem H1 and Propositions H2, H3 (theorist.md).  E_j = nu^j S_2, j mod 11.
For every exceptional X with Hom^*(T'X, X) = k in degree 0 (T' = nu^6[-7]), one-way (Hom^*(X, T'X) = 0 = row b) or two-way (not 0):
  sum a = sum_j dim Hom^*(X, E_j);  shape = is a = delta_i + delta_{i+5};  T1 = dim Hom^*(T_1 X, X);  o = dim Hom^1(T'X, T_2 X) (0 => return, Prop. H3);
  C = the m with cone(f) ~ E_m[*], printed as "E_{i+5}" if m = i+5, "other E", or "no E";  ret = does C return at (11,13).
Objects X in V_1 or V_2 are dropped.  The generator of objects is that of rounds/169/theorist_half.py.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/theorist_rowb.py REL NRANDOM [--prime p] [--seed s] [--plant=zero]     (zero: f := 0 in the cone)"""
import sys, io, contextlib, collections, time
A = sys.argv; NR = int(A[2]); t0 = time.time(); sys.argv = ["x", A[1], "12,14", "11,13", "6,7", "11", "0"] + A[3:]
sys.path.insert(0, "workshop/rounds/169")
with contextlib.redirect_stdout(io.StringIO()): import theorist_half as H
H.NR = NR; H.rng.seed(H.seed); tot = lambda X, Y: sum(H.homs(X, Y).values()); c = collections.Counter(); low = lambda X: H.shift(X, min(X.degs()))
E = [H.mod((2, 2))]
for j in range(10): E.append(H.nupow(E[-1], 1))
assert H.iso(H.T(E[0], H.T2), E[0]) and [tot(E[0], e) for e in E] == [1, 1] + [0] * 9, "not an exceptional 11-cycle"
for kind, X in H.objects():
    if H.homs(X, X) != {0: 1}: continue
    S = H.T(X, H.TH)
    if H.homs(S, X) != {0: 1} or H.iso(H.T(X, H.T1), X) or H.iso(H.T(X, H.T2), X): continue
    a = [tot(X, e) for e in E]; I = [i for i in range(11) if a == [int(j in (i, (i + 5) % 11)) for j in range(11)]]
    C = H.cone(S, X, H.pick(S, X, H.rng, zero=H.plant)[0]); M = [j for j, e in enumerate(E) if H.iso(low(C), low(e))]
    w = "no E" if not M else "E_{i+5}" if I and M == [(I[0] + 5) % 11] else "other E"
    c["two-way" if H.homs(X, S) else "one-way", "sum a = %d" % sum(a), "shape %s" % bool(I), "T1 = %d" % tot(H.T(X, H.T1), X),
      "o = %d" % H.homs(S, H.T(X, H.T2)).get(1, 0), "C = " + w, "ret %s" % (H.ret(C, [11])[0] == (11, 13))] += 1
print("REL %s F_%d seed %d, uniserials + %d random%s (%.0f s)" % (H.rel, H.NU["P"], H.seed, NR, " PLANT f = 0" if H.plant else "", time.time() - t0))
for k, v in sorted(c.items()): print("  ", " | ".join(k), ":", v)
