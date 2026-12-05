"""Skeptic, round 146: a control where a Groebner-only NO is TRUE, for the iso test used by E-368 (round-134 E.iso +
the round-145 associativity check).  Star quiver 1 -> y -> 6, y = 2..5 (four middles), Hom(1,6) of dimension 2:
A_lam = kQ / (p4 - p2 - p3, p5 - p2 - lam p3), p_y = (1->y)(y->6).  For every lam not in {0, 1} all A_lam have the same
Cartan matrix, the same arrows (irr), the same profile (rank 1 through every middle) and are associative (genuine
algebras); the ordered cross-ratio of the four image lines of p2..p5 in Hom(1,6), which equals lam, is a label-preserving
iso invariant (a label-preserving iso scales each arrow, hence maps each line p_y to itself, so it induces a linear map
of Hom(1,6) fixing four lines; such a map preserves their cross-ratio).  So A_a ~ A_b iff a = b: a Groebner-only truth.
The 'engine error' is a misread coefficient (lam = 2 read as 3).  The table of A_lam is built on the own engine (OwnCat).
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/146/skeptic_xratio.py   (seconds) -> skeptic_xratio.out"""
import sys, types, itertools, collections
sys.path.insert(0, 'workshop/rounds/145')
import networkx as nx
import toolsmith_ownendt as T
from toolsmith_ownendt import E, R143, OwnCat
from fractions import Fraction

G = nx.MultiDiGraph()
for y in (2, 3, 4, 5): G.add_edge(1, y, key=0); G.add_edge(y, 6, key=0)
def p(y): return ((1, y, 0), (y, 6, 0))
def rels(lam, s2=1):
    """s2: rescaling of arrow 1->2 (a torus image of A_lam when s2 != 1)."""
    return [{p(4): Fraction(1), p(2): Fraction(-s2), p(3): Fraction(-1)}, {p(5): Fraction(1), p(2): Fraction(-s2), p(3): -Fraction(lam)}]

class AlgTable(E.EndT):
    """multiplication table of kQ/I on the own engine, in the E.EndT format ('f then g' = path concatenation)."""
    def __init__(s, rl):
        A = types.SimpleNamespace(quiver=G, arrowRels=rl, rels=[[[a[0] for a in q] + [q[-1][1]] for q in r] for r in rl])
        s.C = OwnCat(A); s.lab = sorted(G.nodes); s.idx = {l: i for i, l in enumerate(s.lab)}; s.T = [(l, None) for l in s.lab]
        s.basis = {(X, Y): s.C.basis(s.lab[X], s.lab[Y]) for X in range(len(s.lab)) for Y in range(len(s.lab))}
    def table(s):
        n = len(s.lab); s.M = {}
        for X, Y, Z in itertools.product(range(n), repeat=3):
            x, y, z = s.lab[X], s.lab[Y], s.lab[Z]; bz = s.basis[(X, Z)]
            s.M[(X, Y, Z)] = [[[Fraction(s.C.mul({f: 1}, {g: 1}, x, y, z).get(c, 0)) for c in bz] for g in s.basis[(Y, Z)]] for f in s.basis[(X, Y)]]
        return s

def child(rl): return sorted(G.nodes), sorted(G.edges(keys=True)), rl

if __name__ == '__main__':
    with T.nolib():
        for name, (eng, ch) in {'TRUTH-NO  engine lam=3, child lam=2': (rels(3), rels(2)),
                                 'TRUTH-NO  engine lam=1/2, child lam=2': (rels(Fraction(1, 2)), rels(2)),
                                 'TRUTH-NO  engine lam=-1, child lam=2': (rels(-1), rels(2)),
                                 'TRUTH-ISO engine lam=2, child lam=2': (rels(2), rels(2)),
                                 'TRUTH-ISO engine lam=2 arrow 1->2 x5, child lam=2': (rels(2, 5), rels(2))}.items():
            Et = AlgTable(eng).table().rad(); nodes, arrows, rl = child(ch)
            Ec = AlgTable(ch).table().rad()
            same = dict(cartan=Et.cartan() == E.alg_cartan(nodes, arrows, rl), irr=Et.irr() == Ec.irr(),
                        profile=R143.profile_E(Et) == R143.profile_E(Ec), nonassoc=T.assoc(Et))
            print(name, same, 'iso_checked:', T.iso_checked(Et, nodes, arrows, rl, 60), flush=True)
