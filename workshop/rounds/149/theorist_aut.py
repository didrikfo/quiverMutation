"""Theorist, round 149: automorphism group of the child quiver Q_c at b5, a4, a5 (arrows copied from theorist_dump.out).
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_aut.py"""
import networkx as nx
from networkx.algorithms.isomorphism import DiGraphMatcher
Q = {'b5': [(2, 1), (3, 2), (4, 7), (5, 11), (6, 7), (7, 3), (8, 5), (9, 8), (10, 9), (11, 4), (11, 6)],
     'a4': [(1, 3), (2, 5), (3, 4), (3, 6), (4, 6), (5, 3), (6, 7), (7, 8), (8, 9), (9, 10), (10, 11)],
     'a5': [(1, 6), (2, 5), (3, 1), (3, 4), (4, 6), (5, 3), (6, 7), (7, 8), (8, 9), (9, 10), (10, 11)]}
for tag, arr in Q.items():
    assert len(set(arr)) == len(arr)  # no multiple arrows, so a quiver automorphism = a digraph automorphism
    G = nx.DiGraph(arr)
    auts = [m for m in DiGraphMatcher(G, G).isomorphisms_iter() if any(k != v for k, v in m.items())]
    print(tag, 'nontrivial quiver automorphisms:', len(auts), auts)
