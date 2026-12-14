"""Skeptic, round 154 (response to referee, item 4): compare the 22 HIT children up to relabelling.
(a) whole child: bound quiver (vertices, arrows, relation generators with term supports, scalars ignored) as a labelled
    graph; networkx isomorphism = same child up to relabelling of vertices/arrows (ignoring scalars is a necessary
    condition only; with it a 'different' verdict is a proof, a 'same' verdict is up to scalars).
(b) core: only the relation generators with >= 2 terms and the arrows they use, same graph, compared up to relabelling,
    and (c) core with each path in a term replaced by its length (chain lengths forgotten except as labels: 'shape').
(0) invariant of the ALGEBRA: Gabriel quiver with each vertex pair labelled (arrow count, Cartan entry), compared up to
    relabelling; different there => non-isomorphic algebras (a proof). (a)-(c) compare the library's presentations.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_sig.py"""
import sys, warnings, itertools; warnings.simplefilter('ignore')
sys.path.insert(0, 'workshop/rounds/154'); sys.path.insert(0, 'workshop/rounds/153')
import networkx as nx
from networkx.algorithms import isomorphism as iso
from skeptic_degen import XB, E, derE
from quivermutation import nakayama as nk
HITS = [('11', '303500030', m, 'diamond') for m in ('F1F1F3F4', 'F1F1F4F3', 'F1F3F4F1', 'F4F8F9F4')] + \
       [('10', '1664', m, 'diamond') for m in ('F2F2F4F5', 'F2F2F5F4', 'F2F4F5F2')] + \
       [('10', '2154', m, 'diamond') for m in ('F1F1F3F4', 'F1F1F4F3', 'F1F3F4F1')] + \
       [('11', '303500030', 'F4F4F8F9', 'other'), ('11', '303500030', 'F4F4F9F8', 'other'), ('10', '505', 'F3F3F5F6', 'other'),
        ('10', '505', 'F3F5F6F3', 'other'), ('10', '3173', 'F1F1F5F6', 'other'), ('10', '3173', 'F1F1F6F5', 'other'),
        ('10', '3984', 'F3F3F6F7', 'other'), ('10', '3984', 'F3F3F7F6', 'other'), ('11', '6656', 'F2F2F6F7', 'other'),
        ('11', '6656', 'F2F2F7F6', 'other'), ('11', '12694', 'F4F4F7F8', 'other'), ('11', '12694', 'F4F4F8F7', 'other')]
def child(n, li, m):
    A = nk.LinearNakayamaAlgebra.fromClassName(li) if len(li) > 6 else nk.LinearNakayamaAlgebra.allOfLength(int(n))[int(li)]
    for k in [int(x) for x in m.split('F')[1:]]: A = XB.J.child_of(A, k)
    return E.child_data(A)
def graph(nodes, arrows, rels, core=False, shape=False):
    G = nx.DiGraph(); used = set()
    rr = [r for r in rels if len(r) >= 2] if core else rels
    for i, r in enumerate(rr):
        G.add_node(('r', i), t='rel%d' % len(r))
        for j, p in enumerate(r):
            G.add_node(('t', i, j), t='term' + ('%d' % len(p) if shape else '')); G.add_edge(('r', i), ('t', i, j), t='')
            if shape:   # endpoints only
                G.add_node(('v', p[0][0]), t='v'); G.add_node(('v', p[-1][1]), t='v')
                G.add_edge(('t', i, j), ('v', p[0][0]), t='s'); G.add_edge(('t', i, j), ('v', p[-1][1]), t='e')
            else:
                for pos, a in enumerate(p): used.add(a); G.add_edge(('t', i, j), ('a', a), t='p%d' % pos)
    if not shape:
        for a in arrows:
            if core and a not in used: continue
            G.add_node(('a', a), t='a'); G.add_node(('v', a[0]), t='v'); G.add_node(('v', a[1]), t='v')
            G.add_edge(('v', a[0]), ('a', a), t='s'); G.add_edge(('a', a), ('v', a[1]), t='t')
    return G
def inv_graph(nodes, arrows, rels):
    C = E.alg_cartan(nodes, arrows, rels); G = nx.DiGraph(); G.add_nodes_from(nodes, t='v')
    for x in nodes:
        for y in nodes:
            na = sum(1 for a in arrows if a[0] == x and a[1] == y)
            c = C[(x, y)]
            if na or c: G.add_edge(x, y, t=(na, int(c)))
    return G
def classes(items, key):
    cl = []
    for name, G in items:
        for c in cl:
            if nx.is_isomorphic(c[0][1], G, node_match=iso.categorical_node_match('t', None),
                                edge_match=iso.categorical_edge_match('t', None)): c.append((name, G)); break
        else: cl.append([(name, G)])
    print(key + ': %d classes' % len(cl))
    for c in cl: print('   ', [x[0] for x in c])
if __name__ == '__main__':
    data = []
    for n, li, m, kind in HITS:
        nodes, arrows, rels = child(n, li, m)
        name = '%s:%s %s' % (n, li, m)
        data.append((kind, name, nodes, arrows, rels))
        bins = [sorted(len(p) for p in r) for r in rels if len(r) >= 2]
        print('%-22s %-7s |Q0| %d |Q1| %d  rels %d  binomial term lengths %s  delta %d'
              % (name, kind, len(nodes), len(arrows), len(rels), bins, derE(nodes, arrows, rels)), flush=True)
    for kind in ('diamond', 'other'):
        S = [x for x in data if x[0] == kind]
        print('==', kind, len(S))
        classes([(x[1], inv_graph(*x[2:])) for x in S], '(0) quiver + Cartan up to relabelling (algebra invariant)')
        classes([(x[1], graph(*x[2:])) for x in S], '(a) whole child up to relabelling')
        classes([(x[1], graph(*x[2:], core=True)) for x in S], '(b) binomial core up to relabelling')
        classes([(x[1], graph(*x[2:], core=True, shape=True)) for x in S], '(c) binomial core shape (term lengths, endpoints)')
