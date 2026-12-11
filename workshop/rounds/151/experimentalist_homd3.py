"""Copy of the round-151 referee's (theorist) homd3.py, rerun by the experimentalist: full Hom complex (H.TH.test, the --hom check of skeptic_ball2) on depth-3 F steps of experimentalist_ball3's walk.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_homd3.py N LO HI"""
import sys, collections
sys.path.insert(0, 'workshop/rounds/151'); sys.path.insert(0, 'workshop/rounds/149'); sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, '.')
import networkx as nx
import experimentalist_ball3 as X
from toolsmith_ownendt import H, J
out = collections.Counter()
sq = [(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)]; C80 = H.TH.build(sq, [{(0, 2, 4): 1, (1, 3, 4): -1}])
print('control E-080 @4 tilting =', H.TH.test(C80, 4, H.TH.child_of(C80, 4))['tilting'], '(expect False)', flush=True)
def chk(A, k, tag, o):
    ch = J.child_of(A, k)
    if ch is None or not nx.is_directed_acyclic_graph(ch.quiver): out['skip'] += 1; return None
    t = H.TH.test(A, k, ch); out['tilting %s' % t['tilting']] += 1
    if not t['tilting']: print('NOT TILTING', tag, t['H'], flush=True)
    return ch
X.check = chk
n, lo, hi = map(int, sys.argv[1:4])
X.walk(n, lo, hi, 3, 3, False)
print(dict(out))
