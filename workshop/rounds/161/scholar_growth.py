"""Round 161 scholar: growth of R_k = sum_v dim H^*(nu^k X)_v = dim Hom^*(A, nu^k X), X = sum of the simples S_i.

If (+)_{k<=0} Hom^*(G, nu^k G) were finitely generated over a commutative Noetherian bigraded k-algebra (the route of
E-399 with Gulliksen's theorem replaced), R_k would be bounded by a polynomial in k.  Prints R_k, running max and local
exponent log(M_2k/M_k)/log 2 (polynomial: tends to a constant; exponential: grows like k).
nu code: rounds/135 maverick_nu2 (loaded as in rounds/155 theorist_ext).
usage (repo root): timeout 9m .venv/bin/python workshop/rounds/161/scholar_growth.py REL K [SECONDS]"""
import sys, time
from math import log
src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
NU = {}
exec(compile(src, "maverick_nu2", "exec"), NU)
rel, K = sys.argv[1], int(sys.argv[2])
lim = float(sys.argv[3]) if len(sys.argv) > 3 else 120
alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
Z = [NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg)) for i in range(1, alg.n + 1)]
R, t0 = [alg.n], time.time()
for k in range(1, K + 1):
    Z = [NU["nu"](z) for z in Z]
    R.append(sum(sum(NU["cohom"](z).values()) for z in Z))
    if time.time() - t0 > lim: break
M = [max(R[:k + 1]) for k in range(len(R))]
print("REL %s n=%d k<=%d (%.0f s)" % (rel, alg.n, len(R) - 1, time.time() - t0))
print("  R_k:", " ".join(map(str, R)))
ks = [k for k in (4, 8, 12, 16, 24, 32, 48, 64, 96, 128) if 2 * k < len(R)]
print("  k: max R, exponent k->2k:", "; ".join("%d: %d->%d, %.2f" % (k, M[k], M[2 * k], log(M[2 * k] / M[k]) / log(2)) for k in ks))
