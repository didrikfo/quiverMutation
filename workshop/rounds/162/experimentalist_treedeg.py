"""Round 162 experimentalist, response to referee: on which tree classes does h(k) = dim HH^*(A, S^k) sit in one degree?

For each quipu Q of order N: one LNA proved to be in a quipu class (coxeterTables.quipuClassLnas, F-032) whose Coxeter key
only Q carries, so the LNA is derived equivalent to kQ and one LNA per quipu is enough.  A key carried by two quipus (F-010):
every such LNA is run and the row is labelled with both names.  Type of Q = adjacency spectral radius <, =, > 2
(Dynkin, Euclidean, wild).  Prints the k in [1-M, -1] at which h(k) has more than one degree.
usage (repo root):  timeout 10m .venv/bin/python workshop/rounds/162/experimentalist_treedeg.py M N [N ...]
"""
import sys, os, time, collections
sys.path.insert(0, '.'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx
import experimentalist_twhh as t
from quivermutation import coxeterTables as ct, quipuForms as qf
from quivermutation.treeSearch import treesOfOrder

def kind(g):
    r = max(np.linalg.eigvalsh(nx.to_numpy_array(g)))
    return 'Euclidean' if abs(r - 2) < 1e-9 else 'Dynkin' if r < 2 else 'wild'

M = int(sys.argv[1])
for N in map(int, sys.argv[2:]):
    t0 = time.time(); K = {qf.formatQuipu(qf.quipuParameters(g)): kind(g) for g in treesOfOrder(N) if qf.quipuParameters(g) is not None}
    names = ct.quipuKeyIndex(N); cov = ct.quipuClassLnas(N); G = collections.defaultdict(list)
    for r, k in ct.lnaKeys(N).items():
        if r in cov: G[k].append(r)
    tally = collections.Counter(); bad = collections.Counter(); hit = set()
    for k, v in sorted(G.items(), key=lambda kv: min(kv[1])):
        q = names[k]; hit.update(q); ty = '/'.join(sorted({K[x] for x in q}))
        for r in ([min(v)] if len(q) == 1 else sorted(v)):
            h = t.dims(t.LNA(r, N), M); multi = [j for j in range(-1, -M, -1) if len(h[j]) > 1]
            tally[ty] += 1; bad[ty] += bool(multi)
            if multi and (len(q) == 1 or r == min(v)):
                print(f"  N={N} {ty} {' | '.join(q)} LNA {t.dig(r)}: several degrees at", t.show({j: h[j] for j in multi}), flush=True)
    print(f"N={N} k={1-M}..-1: LNAs run {dict(tally)}, with a several-degree column {dict(bad)}; quipus reached {len(hit)} of {len(K)}; {time.time()-t0:.0f}s", flush=True)
