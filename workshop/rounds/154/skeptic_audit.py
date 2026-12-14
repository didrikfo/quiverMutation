"""Skeptic, round 154 (agenda 1d): audit of the library's `arrowPaths.idealBasis` and `procedure._nullSpace` in the case
the held-out B'-type children expose: ideals that agree in every slot DIMENSION and differ only in the slot SUBSPACE.
A bug there that kept dimensions would give a same-Cartan wrong child (Cartan-level checks blind; only Groebner sees it).

(A) span check: for each held-out child ch and each of its certified same-profile degenerations B' (skeptic_degen),
    in every slot (x, y): span(ap.idealBasis) == own span (own path enumeration skeptic_lines.paths, all u r w, own rref),
    for ch and for B'; library and own agree on WHICH slots differ between ch and B'; ap.isInIdeal(ch, g) agrees with own
    membership for every generator g of B'.
(B) in-flight check: while the library computes each child along the walks (J.child_of = quiverMutationAtVertex +
    reducePathAlgebra), every call of ap.idealBasis and procedure._nullSpace is checked against own code (span equality;
    for _nullSpace also: every vector in the kernel, count = ncols - rank).
(P) power: the same checkers on PLANTED dimension-preserving corruptions (one coefficient of one idealBasis row with >= 2
    terms negated; one _nullSpace vector with a second free column added) must say DIFF.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_audit.py [sample8]
"""
import sys, json, random, collections, warnings
sys.path.insert(0, 'workshop/rounds/154'); sys.path.insert(0, 'workshop/rounds/153')
warnings.simplefilter('ignore')
from fractions import Fraction
import networkx as nx
import skeptic_degen as D
from skeptic_degen import XB, SL, E, derE, R143, rref
from quivermutation import nakayama as nk, procedure, arrowPaths as ap

HELD = ['F1F1F3F4', 'F1F3F4F1', 'F4F8F9F4', 'F4F4F8F9', 'F4F4F9F8']   # a4's ball at n = 11, a4 itself excluded
ROOT = '303500030'
T = collections.Counter(); PLANT = [None]

def rank(rows): return len(rref(rows)[0]) if rows else 0
def same_span(U, V): return rank(U) == rank(V) == rank(U + V)

def own_slot(arrows, rels, x, y):
    B = SL.paths(arrows, x, y); ix = {p: i for i, p in enumerate(B)}; rows = []
    for r in rels:
        if not r: continue
        p0 = next(iter(r)); a, b = p0[0][0], p0[-1][1]
        for u in SL.paths(arrows, x, a):
            for w in SL.paths(arrows, b, y):
                v = [Fraction(0)] * len(B)
                for p, c in r.items(): v[ix[u + p + w]] += Fraction(c)
                rows.append(v)
    return B, ix, rref(rows)[0] if rows else []

def lib_rows(piv, ix, n):
    out = []
    for head, row in piv.items():
        v = [Fraction(0)] * n
        for p, c in row.items(): v[ix[p]] += Fraction(c)
        out.append(v)
    return out

# ------------------------------------------------------------------ (B) in-flight wrappers
_ib, _ns = ap.idealBasis, procedure._nullSpace
def ib_checked(quiver, relations, s, t):
    piv = piv0 = _ib(quiver, relations, s, t)
    if PLANT[0] == 'ib':
        for h, row in piv.items():
            if len(row) >= 2:
                k = max(row); row = dict(row); row[k] = -row[k]; piv = dict(piv); piv[h] = row; break
    arrows = [(x, y, kk) for x, y, kk in quiver.edges(keys=True)]
    B, ix, own = own_slot(arrows, [dict(r) for r in relations], s, t)
    T[('idealBasis calls', PLANT[0])] += 1
    T[('idealBasis calls with a >= 2-term row', PLANT[0])] += any(len(r) >= 2 for r in piv.values())
    if PLANT[0] == 'ib' and piv is not piv0:    # truth of the plant, decided before the checker: did the span change?
        T[('ib plant applied; span really changed', not same_span(lib_rows(piv, ix, len(B)), lib_rows(piv0, ix, len(B))))] += 1
    if not same_span(lib_rows(piv, ix, len(B)), own) or len(piv) != len(own): T[('idealBasis DIFF', PLANT[0])] += 1
    return piv

def ns_checked(columns, rows):
    sol = _ns(columns, rows)
    multi = any(sum(1 for v in s.values() if v) >= 2 for s in sol)
    T[('_nullSpace calls with a >= 2-term kernel vector', PLANT[0])] += multi
    if PLANT[0] == 'ns' and multi:   # negate one coefficient of the first >= 2-term vector: same count, other span
        sol = [dict(s) for s in sol]; i = next(j for j, s in enumerate(sol) if sum(1 for v in s.values() if v) >= 2)
        c = max(k for k, v in sol[i].items() if v); sol[i][c] = -sol[i][c]
    order = list(columns); M = [[Fraction(r.get(c, 0)) for c in order] for r in rows.values()]
    own = XB.nullspace(M, len(order)); S = [[Fraction(s.get(c, 0)) for c in order] for s in sol]
    T[('_nullSpace calls', PLANT[0])] += 1
    ok = (len(S) == len(own) and same_span(S, own) and all(sum(a * b for a, b in zip(r, v)) == 0 for r in M for v in S))
    if not ok: T[('_nullSpace DIFF', PLANT[0])] += 1
    return sol

def in_flight(A, moves):
    ap.idealBasis = ib_checked; procedure._nullSpace = ns_checked
    try:
        for k in moves: A = XB.J.child_of(A, k)
    finally:
        ap.idealBasis = _ib; procedure._nullSpace = _ns
    return A

def span_check(mv):
    A = nk.LinearNakayamaAlgebra.fromClassName(ROOT); m = [int(x) for x in mv.split('F')[1:]]
    ch = in_flight(A, m)
    nodes, arrows, rels = E.child_data(ch); Q = nx.MultiDiGraph(); Q.add_nodes_from(nodes); Q.add_edges_from(arrows)
    P0 = R143.profile_alg(nodes, arrows, rels); d0 = derE(nodes, arrows, rels); ncert = 0
    for how, R2 in D.degenerations(nodes, arrows, rels, 80, random.Random(154)):
        if R143.profile_alg(nodes, arrows, R2) != P0 or derE(nodes, arrows, R2) == d0: continue
        ncert += 1; dslots = 0
        for x in nodes:
            for y in nodes:
                if x == y or not SL.paths(arrows, x, y): continue
                B, ix, o1 = own_slot(arrows, rels, x, y); _, _, o2 = own_slot(arrows, R2, x, y)
                l1 = lib_rows(_ib(Q, rels, x, y), ix, len(B)); l2 = lib_rows(_ib(Q, R2, x, y), ix, len(B))
                T['slots checked'] += 2
                if not same_span(l1, o1) or not same_span(l2, o2): T['slot span DIFF lib vs own'] += 1
                assert len(o1) == len(o2)                       # dimension-preserving (flat limit)
                if not same_span(o1, o2):
                    dslots += 1; T['slots where ch and B\' differ (own)'] += 1
                    if same_span(l1, l2): T['library misses a differing slot'] += 1
        for g in R2:
            own_in = same_span(own_slot(arrows, rels, g and next(iter(g))[0][0], next(iter(g))[-1][1])[2] +
                               [[Fraction(g.get(p, 0)) for p in SL.paths(arrows, next(iter(g))[0][0], next(iter(g))[-1][1])]],
                               own_slot(arrows, rels, next(iter(g))[0][0], next(iter(g))[-1][1])[2])
            T[('isInIdeal(ch, gen of B\') agrees with own', ap.isInIdeal(Q, rels, g) == own_in)] += 1
            if not own_in: T['generators of B\' outside I(ch)'] += 1
        print('  %s  certified B\' %d: %d slots differ (same dims)' % (mv, ncert, dslots), flush=True)

if __name__ == '__main__':
    print('(A)+(B) on the held-out children of the n = 11 ball of %s' % ROOT, flush=True)
    for mv in HELD: span_check(mv)
    if 'sample8' in sys.argv:
        S = json.load(open('workshop/rounds/153/experimentalist_bprime_sample_n8.json'))['other']
        for li, moves, d in S: in_flight(nk.LinearNakayamaAlgebra.allOfLength(8)[li], moves)
        print('(B) also on the 188 E-387 n = 8 sample walks', flush=True)
    print('(P) planted dimension-preserving corruptions', flush=True)
    for pl in ('ib', 'ns'):
        PLANT[0] = pl
        for mv in HELD:
            try: in_flight(nk.LinearNakayamaAlgebra.fromClassName(ROOT), [int(x) for x in mv.split('F')[1:]])
            except Exception as e: T[('planted run raised', pl, type(e).__name__)] += 1
    PLANT[0] = None
    for k in ('slot span DIFF lib vs own', 'library misses a differing slot', ('idealBasis DIFF', None), ('_nullSpace DIFF', None),
              ('idealBasis DIFF', 'ib'), ('_nullSpace DIFF', 'ns')): T[k] += 0
    for k, v in sorted(T.items(), key=str): print('  ', v, k)
