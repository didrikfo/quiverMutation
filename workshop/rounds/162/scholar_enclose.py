"""Round 162 scholar: rigorous enclosures of the Serre dimensions from finitely many k (subadditivity, scholar.md Lemma E):
uSdim <= -m(k)/k and lSdim >= -M(k)/k for every k >= 1, m/M = min lowest / max highest degree of nu^k S_i.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/162/scholar_enclose.py REL K SECONDS p,q p,q"""
import sys, time
from fractions import Fraction as Fr
src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
NU = {}
exec(compile(src, "maverick_nu2", "exec"), NU)
rel, K, lim = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
sl = sorted(Fr(int(x.split(",")[1]), int(x.split(",")[0])) for x in sys.argv[4:])
alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
Z = [NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg)) for i in range(1, alg.n + 1)]
t0, m, M = time.time(), [0], [0]
for k in range(1, K + 1):
    Z = [NU["nu"](z) for z in Z]
    ds = [t for z in Z for (_, t) in NU["cohom"](z)]
    m.append(min(ds)); M.append(max(ds))
    if time.time() - t0 > lim: break
N = len(m) - 1
for a in range(1, N + 1):
    for b in range(1, N + 1 - a): assert m[a + b] >= m[a] + m[b] and M[a + b] <= M[a] + M[b]   # subadditivity, a theorem
up, kup = min((Fr(-m[k], k), k) for k in range(1, N + 1)); lo, klo = max((Fr(-M[k], k), k) for k in range(1, N + 1))
print("REL %s n=%d k<=%d (%.0f s): uSdim <= %s = %.4f (k=%d), lSdim >= %s = %.4f (k=%d); family slopes %s = %.4f, %s = %.4f; gaps %.4f, %.4f%s"
      % (rel, alg.n, N, time.time() - t0, up, up, kup, lo, float(lo), klo, sl[0], float(sl[0]), sl[-1], float(sl[-1]), up - sl[-1], sl[0] - lo,
         "" if up >= sl[-1] and lo <= sl[0] else "   CONTRADICTION with the family slopes"))
