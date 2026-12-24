"""Round 162 scholar: one-step heart certificate at every LNA B in the Coxeter-key group of REL (Prop. T of scholar.md).
B certifies the lo half at a if nu^a S_i lies in D^{>= -s_max a} for all simples S_i of B, the hi half if nu^a S_i in D^{<= -s_min a}.
usage (repo root): timeout 9m .venv/bin/python workshop/rounds/162/scholar_heart.py REL K p,q p,q SHARD NSHARDS [SECONDS]"""
import sys, time
from fractions import Fraction as Fr
import numpy as np
src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
NU = {}
exec(compile(src, "maverick_nu2", "exec"), NU)
Q = 1000003

def kup(rel):
    U = NU["Alg"](rel).U
    return tuple(U[1:])
def key(U):
    n = len(U)
    C = np.array([[1 if i <= j < U[i] else 0 for j in range(n)] for i in range(n)], dtype=np.int64)
    Ci = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1, -1, -1):
        Ci[i, i] = 1
        for j in range(i + 1, n): Ci[i, j] = -int(C[i, i + 1:j + 1] @ Ci[i + 1:j + 1, j])
    S = (Ci.T @ C) % Q; T = S; out = []
    for _ in range(n): out.append(int(np.trace(T)) % Q); T = T @ S % Q
    return tuple(out)
def rels(U):
    """digit string from the ends of the projectives: a minimal relation j -> U_j + 1 when U_{j+1} > U_j"""
    n = len(U)
    return "".join(str(U[j] + 1 - (j + 1)) if j + 1 < n and U[j] < n and U[j + 1] > U[j] else "0" for j in range(n - 2))
def allU(n):
    def rec(M):
        i = len(M) + 1
        if i > n: yield tuple(M); return
        for m in range(max(min(i + 1, n), M[-1] if M else 0), n + 1): yield from rec(M + [m])
    yield from rec([])

rel, K = sys.argv[1], int(sys.argv[2]); pq = [tuple(map(int, x.split(","))) for x in sys.argv[3:5]]
shard, ns = int(sys.argv[5]), int(sys.argv[6]); lim = float(sys.argv[7]) if len(sys.argv) > 7 else 500
smin, smax = sorted(Fr(q, p) for p, q in pq)
n = len(rel) + 2; k0 = key(kup(rel)); t0 = time.time()
grp = []
for U in allU(n):
    if key(U) == k0:
        r = rels(U); assert kup(r) == U; grp.append(r)
assert rel in grp
print("REL %s n=%d slopes %s %s: key group of %d LNAs (%.0f s); shard %d/%d" % (rel, n, smin, smax, len(grp), time.time() - t0, shard, ns), flush=True)
for r in grp[shard::ns]:
    if time.time() - t0 > lim: print("time cap; stopped before", r); break
    alg = NU["Alg"](r); NU["ALG"] = alg; NU["NV"] = n
    Z = [NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg)) for i in range(1, n + 1)]
    L, H = [], []
    for a in range(1, K + 1):
        Z = [NU["nu"](z) for z in Z]
        ds = [t for z in Z for (_, t) in NU["cohom"](z)]
        L.append(min(ds) + smax * a); H.append(max(ds) + smin * a)
    print("  %s lo offset [%s, %s] best a=%d%s | hi offset [%s, %s] best a=%d%s" % (r, min(L), max(L), L.index(max(L)) + 1,
          " LO-CERT" if max(L) >= 0 else "", min(H), max(H), H.index(min(H)) + 1, " HI-CERT" if min(H) <= 0 else ""), flush=True)
