# Positive control for cohom()/torsion() (adapted from the round-146 referee check).
# Referee power test: schurian algebra with H_2 = Z (octahedral poset a_i < b_j < c_k), twisted commutativity.
import sys, types, itertools
sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, 'workshop/rounds/146')
import networkx as nx
import toolsmith_ownendt as T
from toolsmith_ownendt import E, R143, OwnCat
import skeptic_twist as ST
from fractions import Fraction
G = nx.MultiDiGraph()
A_, B_, C_ = (1, 2), (3, 4), (5, 6)
for a in A_:
    for b in B_: G.add_edge(a, b, key=0)
for b in B_:
    for c in C_: G.add_edge(b, c, key=0)
def p(a, b, c): return ((a, b, 0), (b, c, 0))
def rels(t):
    return [{p(a, 3, c): Fraction(1), p(a, 4, c): -(Fraction(t) if (a, c) == (1, 5) else Fraction(1))} for a in A_ for c in C_]
class Tab(E.EndT):
    def __init__(s, rl):
        A = types.SimpleNamespace(quiver=G, arrowRels=rl, rels=[[[x[0] for x in q] + [q[-1][1]] for q in r] for r in rl])
        s.C = OwnCat(A); s.lab = sorted(G.nodes); s.idx = {l: i for i, l in enumerate(s.lab)}; s.T = [(l, None) for l in s.lab]
        s.basis = {(X, Y): s.C.basis(s.lab[X], s.lab[Y]) for X in range(6) for Y in range(6)}
    def table(s):
        s.M = {}
        for X, Y, Z in itertools.product(range(6), repeat=3):
            x, y, z = s.lab[X], s.lab[Y], s.lab[Z]; bz = s.basis[(X, Z)]
            s.M[(X, Y, Z)] = [[[Fraction(s.C.mul({f: 1}, {g: 1}, x, y, z).get(c, 0)) for c in bz] for g in s.basis[(Y, Z)]] for f in s.basis[(X, Y)]]
        return s
with T.nolib():
    E1 = Tab(rels(1)).table().rad()
    S, C4, dZ, dB, reps = ST.cohom(E1)
    print('octahedron: |S|', len(S), '|C4|', len(C4), 'dimZ', dZ, 'dimB', dB, 'dimH_Q', len(reps), 'smith', ST.torsion(E1, S, C4))
    nodes, arrows = sorted(G.nodes), sorted(G.edges(keys=True))
    for t in (1, 2, -1, Fraction(1, 3)):
        Et = Tab(rels(t)).table().rad()
        same = dict(cartan=Et.cartan() == E.alg_cartan(nodes, arrows, rels(1)), irr=Et.irr() == E1.irr(),
                    profile=R143.profile_E(Et) == R143.profile_E(E1), nonassoc=T.assoc(Et))
        print('engine t=%s vs child t=1' % t, same, T.iso_checked(Et, nodes, arrows, rels(1), 60), flush=True)
