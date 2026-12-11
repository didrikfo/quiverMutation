"""Experimentalist, round 151: why does rig() say 'other(max paths 2)'?  Walk the depth-<= D F ball from the LNAs of
length n (same walk and dedup as experimentalist_ball3, no per-link checks) and, for each acyclic child with at most 2
paths per slot that skeptic_lines.analyse refuses, print the failed assertion and the minimal 2-path slots (diamonds).
Also, on EVERY distinct child: the torus coefficient-moduli count of the library presentation, m = (number of term
ratios p_j / p_1 over all relations) - rank of their arrow-exponent vectors.  m = 0: every choice of nonzero
coefficients on the same supports is reached by rescaling arrows (no modulus in the coefficients of this presentation);
m > 0: a candidate modulus (printed).  A screen on the presentation, not a classification of the variety.
Controls (N = 0): a planted Gr(2, 4) slot with a cross-ratio modulus (truth m = 1); Kronecker and square (truth 0).
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_other.py N [D]"""
import sys, collections, warnings
sys.path.insert(0, 'workshop/rounds/151'); sys.path.insert(0, 'workshop/rounds/149'); sys.path.insert(0, 'workshop/rounds/145')
warnings.simplefilter('ignore')
import networkx as nx
import experimentalist_ball3 as X
import skeptic_lines as SL
from toolsmith_ownendt import E, J
from quivermutation import nakayama as nk, mutation

n = int(sys.argv[1]); D = int(sys.argv[2]) if len(sys.argv) > 2 else 3
import sympy as sp
def moduli(arrows, rels):
    ix = {a: i for i, a in enumerate(arrows)}; rows = []
    for r in rels:
        ps = list(r)
        for q in ps[1:]:
            v = [0] * len(arrows)
            for a in q: v[ix[a]] += 1
            for a in ps[0]: v[ix[a]] -= 1
            rows.append(v)
    return len(rows) - (sp.Matrix(rows).rank() if rows else 0), len(rows)
if n == 0:   # controls for the moduli screen
    # PLANT (truth: one modulus): 4 paths 0 -> m_i -> 5, I in that slot = span(p1 + p3 + p4, p2 + p3 + t p4): a point of
    # Gr(2, 4) (dim 4) modulo the 3-dim effective torus -> the cross-ratio t survives.
    arr = [(0, i, 0) for i in (1, 2, 3, 4)] + [(i, 5, 0) for i in (1, 2, 3, 4)]
    P = [((0, i, 0), (i, 5, 0)) for i in (1, 2, 3, 4)]
    print('PLANT Gr(2,4) slot: moduli, ratios =', moduli(arr, [{P[0]: 1, P[2]: 1, P[3]: 1}, {P[1]: 1, P[2]: 1, P[3]: 7}]), '(truth: m = 1)')
    # controls with truth 0
    arr2 = [(1, 2, 0), (1, 2, 1), (2, 3, 0), (2, 3, 1)]
    print('Kronecker xu = yv, xv = 2 yu: moduli, ratios =', moduli(arr2, [{((1, 2, 0), (2, 3, 0)): 1, ((1, 2, 1), (2, 3, 1)): -1}, {((1, 2, 0), (2, 3, 1)): 1, ((1, 2, 1), (2, 3, 0)): -2}]), '(truth 0: x/y and u/v scale both)')
    sq = [(1, 2, 0), (1, 3, 0), (2, 4, 0), (3, 4, 0)]
    print('square ab = cd: moduli, ratios =', moduli(sq, [{((1, 2, 0), (2, 4, 0)): 1, ((1, 3, 0), (3, 4, 0)): -1}]), '(truth 0)')
    sys.exit()
MOD = collections.Counter()
seen = set(); tally = collections.Counter(); shown = 0
def go(A, d, tag):
    global shown
    for k in sorted(A.quiver.nodes):
        if not mutation.mutationIsPossibleAtVertex(A, k): continue
        ch = J.child_of(A, k)
        if ch is None or not nx.is_directed_acyclic_graph(ch.quiver): continue
        kc = X.key_of(ch)
        if kc in seen: continue
        seen.add(kc)
        nodes, arrows, rels = E.child_data(ch); Al = SL.Alg(nodes, arrows, rels)
        mx = max(len(v) for v in Al.P.values())
        m, nr = moduli(arrows, rels); MOD[(m, 'ratios %d' % nr)] += 1
        if m > 0: print('MODULUS? %s F%d d%d m=%d rels %s' % (tag, k, d, m, rels), flush=True)
        if mx == 2:
            try: SL.analyse(nodes, arrows, rels)
            except AssertionError as e:
                two = [(x, y) for x in nodes for y in nodes if len(Al.P[(x, y)]) == 2]
                up = lambda a, b: bool(Al.P[(a, b)])
                mins = [q for q in two if not any(q2 != q and up(q[0], q2[0]) and up(q2[1], q[1]) for q2 in two)]
                why = 'minimal diamonds %d' % len(mins) if len(mins) != 1 else 'one diamond, not u.D.w: ' + str(e)[:40]
                tally[why] += 1
                if shown < 6:
                    shown += 1
                    print('%s F%d d%d: %s; diamonds %s, Cartan on them %s' % (tag, k, d, why, mins, [Al.dim(*q) for q in mins]))
        if d < D: go(ch, d + 1, '%s F%d' % (tag, k))
for i, A0 in enumerate(nk.LinearNakayamaAlgebra.allOfLength(n)): go(A0, 1, 'LNA%d' % i)
print('n = %d depth <= %d distinct children: %d' % (n, D, len(seen)))
for k, v in tally.items(): print('  ', v, k)
for k, v in sorted(MOD.items()): print('   moduli m=%d, %s: %d children' % (k[0], k[1], v))
