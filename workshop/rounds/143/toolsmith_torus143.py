# Round 143 toolsmith, response to referee item 2: port of the skeptic's scratch script sk_torus.py (coefficient-rescale plants;
# same quiver, same monomials; truth from the torus lattice). usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/143/toolsmith_torus143.py
import sys, itertools
sys.path.insert(0, 'workshop/rounds/143'); sys.argv=[sys.argv[0]]
import toolsmith_endt357 as T
E = T.E
import sympy as sp
from fractions import Fraction
res = []
for w in ('b','a'):
    for d, mv, A, k, ch in T.steps(w):
        nodes, arrows, rels = E.child_data(ch)
        Et = E.EndT(A, k).table().rad()
        bins = [i for i, r in enumerate(rels) if len(r) == 2]
        if not bins: continue
        C0 = E.alg_cartan(nodes, arrows, rels); P0 = T.profile_alg(nodes, arrows, rels)
        # torus matrix: row per binomial, exponent q - p over arrows
        M = []
        for i in bins:
            (p, a), (q, b) = sorted(rels[i].items())
            row = [0]*len(arrows)
            for x in q: row[arrows.index(x)] += 1
            for x in p: row[arrows.index(x)] -= 1
            M.append(row)
        K = sp.Matrix(M).T.nullspace()   # v with v.M = 0
        K = [list(v*sp.lcm([sp.fraction(c)[1] for c in v])) for v in K]
        # plants: multiply binomial coefficient(s) by mu in {-1, 2, 3}
        cands = [((i, mu),) for i in bins for mu in (-1, 2)] + [((i, -1), (j, -1)) for i, j in itertools.combinations(bins, 2)] + [((i, 2), (j, 3)) for i, j in itertools.combinations(bins, 2)]
        for c in cands:
            R2 = [dict(r) for r in rels]; mus = {i: 1 for i in bins}
            for i, mu in c:
                (p, a), (q, b) = sorted(R2[i].items()); R2[i] = {p: a, q: b*mu}; mus[i] = mu
            if E.alg_cartan(nodes, arrows, R2) != C0: verdict='cartan-changed'; truth='-'
            else:
                # torus truth: ISO iff prod mu_i^{v_i} = 1 for all v in K (else: torus cannot; truth unknown)
                ok = all(sp.prod([sp.Integer(mus[bins[j]])**v[j] for j in range(len(bins))]) == 1 for v in K)
                truth = 'ISO(torus)' if ok else 'torus-fails'
                prof = 'profEQ' if T.profile_alg(nodes, arrows, R2) == P0 else 'profNO'
                verdict = prof + ' ' + E.iso(Et, nodes, arrows, R2, 60)
            res.append((w, d, len(bins), len(K), c, truth, verdict)); print(res[-1], flush=True)
import collections
print(collections.Counter((r[5], r[6]) for r in res))
