"""Round 170 experimentalist, answer to the referee: the parity certificate over the four whole key groups (n = 12).
For every LNA of the group: number of classes x in L/2L with C(x,x) odd, L = ker g(Phi), and q_S; tabulated by quipu.
Shares with experimentalist_hand.py only the library Cartan matrix (lattice here: Smith form; there: saturation by minors).
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_groups.py
"""
import collections, itertools
import sympy as sp
import experimentalist_exactlat as E
from quivermutation import coxeterTables as ct
from quivermutation.quipuForms import quipuForAlmostSeparateLNA
x, N = E.X, 12
T = [("2302304000", "2400240030", (x + 1) ** 2), ("2222240030", "2230240000", (x + 1) ** 2),
     ("2222302300", "2224002230", (x + 1) ** 2), ("2222303030", "2302500030", (x + 1) ** 2 * (x ** 2 + 1))]
keys = ct.lnaKeys(N)
for a, b, g in T:
    ta, tb = (tuple(map(int, s)) for s in (a, b)); grp = [r for r, k in keys.items() if k == keys[ta]]; assert keys[ta] == keys[tb]
    quip = lambda r: quipuForAlmostSeparateLNA(N, list(r)); qa, qb = quip(ta), quip(tb); tab = collections.Counter(); qs = {}
    for r in grp:
        C = sp.Matrix(ct.lnaCartanMatrix(N, r)); Phi = -C.T.inv() * C
        V = sp.Matrix(E.satker(E.polyval(g, Phi))); G = (V * C * V.T).tolist(); m = len(G)
        odd = sum(sum(v[i] * int(G[i][j]) * v[j] for i in range(m) for j in range(m)) % 2 for v in itertools.product((0, 1), repeat=m))
        q = quip(r); nm = "none" if q is None else "quipu(a)" if q == qa else "quipu(b)" if q == qb else str(q)
        s = qs.setdefault(E.Z.qS(E.Z.imat((C + C.T).tolist())), len(qs)); tab[(nm, odd, s)] += 1
    print(f"group of {len(grp)}: a={a} b={b} g={g}  rank {m}, {2 ** m} classes")
    for (nm, odd, s), c in sorted(tab.items()): print(f"   {nm:9s} odd classes {odd:2d}  q_S class #{s}  : {c} LNAs", flush=True)
