"""Skeptic, round 149 (T5 / H-023): J = 0 / S_i != 0 plant against the library gate.
Claim (library scope): a gate-admitted vertex has S_i = 0.  Proof: `procedure.isMutable` (default
allowCycleAbove = False) returns False when `hasCycleUpstream(Q, i)`, which counts i itself on an oriented cycle or
a loop; if i lies on no oriented cycle of Q then every path i ~> i is trivial, so e_i rad(Lambda) e_i = 0 and
S_i (a subspace of it, rounds/145/scholar_h023chain.md) is 0.  Hence on library steps Hom(P_i^*[1], Lambda) = J.
Machine check: the round-145 random cyclic generator (scholar_c2.py: n = 2-4, path-length cap N, random zero and
binomial relations), Hom / J / S_i from experimentalist_lemma.lhs_rhs (module maps, no library code); every vertex
with J = 0 and S_i != 0 (the plant) is offered to the library gate (default and allowCycleAbove = True) and to
`mutation.isTiltingAtVertex`.  Also checked on every vertex: S_i != 0 => i on an oriented cycle.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_si.py NRANDOM SEED [SEED ...]"""
import sys, random, warnings
sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, '.')
warnings.simplefilter('ignore')
import networkx as nx
from experimentalist_lemma import Alg, lhs_rhs
from quivermutation import procedure, mutation

def lib(n, arr, rels, N, A):
    Q = nx.MultiDiGraph(); Q.add_nodes_from(range(n))
    key = {}
    for name, (s, t) in arr.items():
        k = Q.add_edge(s, t); key[name] = (s, t, k)
    R = [{tuple(key[a] for a in p): c for p, c in r.items()} for r in rels]
    # the truncation "all paths of length N" as monomial relations (A's ideal), only those not already in rels
    R += [{tuple(key[a] for a in p): 1} for p, s in A.allp if len(p) == N]
    return Q, R

def onCycle(n, arr, v):
    G = nx.DiGraph(); G.add_nodes_from(range(n)); G.add_edges_from(arr.values())
    return any(v in c for c in nx.simple_cycles(G))

if __name__ == '__main__':
    nr = int(sys.argv[1]); seeds = [int(x) for x in sys.argv[2:]] or [149]
    tot = dict(vertices=0, S_nonzero=0, S_nonzero_offcycle=0, plants=0, gate_default_true=0, gate_bypass_true=0,
               tilting_true=0, gate_true_with_S=0)
    # the hand example first: a: 0->1, b: 1->0, I = (aba, bab), i = 0
    cases = [(2, {'a': (0, 1), 'b': (1, 0)}, [{('a', 'b', 'a'): 1}, {('b', 'a', 'b'): 1}], 4, 'hand')]
    for seed in seeds:
        rnd = random.Random(seed)
        for t in range(nr):
            n = rnd.randint(2, 4); arr = {}
            for k in range(rnd.randint(n - 1, n + 2)):
                s, u = rnd.sample(range(n), 2); arr[f'x{k}'] = (s, u)
            N = rnd.randint(2, 4); A0 = Alg(n, arr, [], N)
            long = [q for q, s in A0.allp if 2 <= len(q) <= N - 1]; rels = []
            for _ in range(rnd.randint(0, 2)):
                if long:
                    p = rnd.choice(long)
                    same = [q for q, s in A0.allp if len(q) >= 2 and q != p and q[0] and
                            arr[q[0]][0] == arr[p[0]][0] and arr[q[-1]][1] == arr[p[-1]][1]]
                    rels.append({p: 1, rnd.choice(same): -1} if same and rnd.random() < 0.4 else {p: 1})
            cases.append((n, arr, rels, N, 'seed%d/%d' % (seed, t)))
    for n, arr, rels, N, tag in cases:
        A = Alg(n, arr, rels, N)
        for v in range(n):
            if not any(s == v for s, _ in arr.values()): continue
            l, r, S, eii = lhs_rhs(A, v); J = r - S; tot['vertices'] += 1
            cyc = onCycle(n, arr, v)
            if S: tot['S_nonzero'] += 1; tot['S_nonzero_offcycle'] += (not cyc)
            Q, R = lib(n, arr, rels, N, A)
            g0 = procedure.isMutable(Q, R, v)
            if g0 and S: tot['gate_true_with_S'] += 1
            if J == 0 and S > 0:
                tot['plants'] += 1
                g1 = procedure.isMutable(Q, R, v, allowCycleAbove=True)
                tt = mutation.isTiltingAtVertex(procedure.toPathAlgebra(Q, R), v)
                tot['gate_default_true'] += g0; tot['gate_bypass_true'] += g1; tot['tilting_true'] += tt
                print('PLANT %s i=%d J=0 S=%d Hom=%d onCycle=%s gate=%s gate(allowCycleAbove)=%s isTilting=%s  arrows=%s rels=%s N=%d'
                      % (tag, v, S, l, cyc, g0, g1, tt, arr, rels, N), flush=True)
    print(tot)
