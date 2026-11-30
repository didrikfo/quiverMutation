"""Round 141 (experimentalist): show and re-verify the isomorphic (relabelled) meetings `comp` uses at depth D.

For every WL-hash bucket holding keys of two different labelled-rule components (the joins the iso rule adds), recover the vertex
bijection from networkx's matcher, apply it to one canonical key and check the result equals the other key exactly (as a set of
edges and relations, coefficients included); print the two LNAs, depths of the node in each ball, and the bijection.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/141/experimentalist_isoshow.py 11 4
"""
import sys, os, pickle, collections
A = sys.argv[1:]; sys.argv = sys.argv[:1]
sys.path.insert(0, 'workshop/rounds/141')
import experimentalist_h032 as h
import networkx as nx
from networkx.algorithms.isomorphism import DiGraphMatcher, categorical_node_match, categorical_edge_match

n, D = int(A[0]), int(A[1]); deeper = dict(x.split(':') for x in A[2:])
G = h.group(n); owner = {}; lab = {x: x for x in G}
def f(x):
    while lab[x] != x: lab[x] = lab[lab[x]]; x = lab[x]
    return x
for nm in sorted(G):
    for side in ('root', 'dual'):
        p = h.fpath(n, nm, side, int(deeper.get(nm, D)), 'on')
        if not os.path.exists(p): continue
        b = pickle.load(open(p, 'rb'))
        for o in b['lnas']:
            if o in lab: lab[f(o)] = f(nm)
        for k, (inc, depth) in b['keys'].items():
            if k in owner: lab[f(owner[k][0])] = f(nm)
            else: owner[k] = (nm, side, depth)
byHash = collections.defaultdict(list)
for k, (nm, side, depth) in owner.items():
    byHash[nx.weisfeiler_lehman_graph_hash(h.keyGraph(k, True), node_attr='t', edge_attr='t', iterations=4)].append((k, nm, side, depth))
nm_, em_ = categorical_node_match('t', None), categorical_edge_match('t', None)
def canon(k):
    E, R = k
    return (tuple(sorted(E)), frozenset(frozenset((tuple(p), c) for p, c in rel) for rel in R))
shown = 0
for v in byHash.values():
    comps = {f(x[1]) for x in v}
    if len(comps) < 2: continue
    for i in range(len(v)):
        for j in range(i + 1, len(v)):
            (ka, a, sa, da), (kb, b, sb, db) = v[i], v[j]
            if f(a) == f(b): continue
            M = DiGraphMatcher(h.keyGraph(ka, True), h.keyGraph(kb, True), node_match=nm_, edge_match=em_)
            if not M.is_isomorphic(): print('hash collision, not iso:', a, b); continue
            m = M.mapping; sig = {u[1]: w[1] for u, w in m.items() if u[0] == 'v'}
            am = {u[1:]: w[1:] for u, w in m.items() if u[0] == 'a'}   # arrow (a, b, key) -> arrow
            E, R = ka
            E2 = tuple(sorted((sig[x], sig[y], mm) for x, y, mm in E))
            R2 = tuple(tuple((tuple(am[ar] for ar in p), c) for p, c in rel) for rel in R)
            ok = canon((E2, R2)) == canon(kb)
            print('%s(%s, node depth %d)  ~  %s(%s, node depth %d): relabelled key equal: %s; %d vertices moved; bijection %s'
                  % (a, sa, da, b, sb, db, ok, sum(1 for x in sig if sig[x] != x), sorted(sig.items())), flush=True)
            shown += 1; lab[f(a)] = f(b)
print('shown', shown)
