"""Round 163 theorist: (i) code checks for theorist_cert.py on the certificate cones C: Hom(P_v, C[t]) = H^t(C)_v, and Serre duality
Hom(X, C[t]) = Hom(C, nu X[-t]);  (ii) lifting to characteristic 0: Hom(W, X[1]) = 0 and Hom(Y, C[1]) = 0 over F_P mean that f and g
lift to Z_(P), hence (Nakayama) the certificate holds over Q.
usage (repo root): timeout 5m .venv/bin/python workshop/rounds/163/theorist_check.py REL p1,q1 p2,q2 [--back]"""
import sys, random
src = open("workshop/rounds/163/theorist_cert.py").read().split('\nif __name__ == "__main__":')[0]
exec(compile(src, "theorist_cert", "exec"))
back = "--back" in sys.argv; a = [x for x in sys.argv[1:] if x != "--back"]
rel = a[0]; (p1, q1), (p2, q2) = [tuple(map(int, x.split(","))) for x in a[1:3]]
alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n; rng = random.Random(1); b1 = b2 = n1 = n2 = 0; nl = []
h = lambda X, Z, t: hom0(X, shift(Z, t))[2]
for i in range(1, alg.n + 1):
    X = NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg)); nX = NU["nu"](X); W = shift(nupow(X, p1), -q1)
    yes, _, C, _ = test(X, (p1, q1), (p2, q2), rng, back=back); assert yes
    f1 = h(X, W, 1) if back else h(W, X, 1); g1 = 0
    if C.degs():
        g1 = h(shift(nupow(C, p2), -q2), C, 1); H = NU["cohom"](C); ds = [t for _, t in H]
        for t in range(min(ds) - 1, max(ds) + 2):
            for v in range(1, alg.n + 1):
                Pv = Cx(); Pv.T[0] = [alg.proj(v)]; n1 += 1; b1 += h(Pv, C, t) != H.get((v, t), 0)
            n2 += 1; b2 += h(X, C, t) != h(C, nX, -t)
    if f1 or g1: nl.append((i, f1, g1))
print("REL %s: Hom(P,C) mismatches %d/%d, Serre mismatches %d/%d; Hom^1 obstruction (S, f, g) nonzero at %s" % (rel, b1, n1, b2, n2, nl or "none: certificate lifts to Q"))
