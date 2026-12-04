"""Round 145 (scholar), referee items 1-2: the C2 condition on a wider sample.
Reuses the referee's Alg / lhs_rhs (experimentalist_lemma.py: Hom(P_i^*[1], Lambda) solved directly as module
maps, independent of the e_i Lambda e_j identification). Same random generator, other seeds. Per vertex with
an out-arrow it records: L1 mismatch; e_i Lambda e_i != k e_i with S_i = 0 (sufficient condition not
necessary); J = 0 with S_i != 0 (the record's J admits, Fosse's hypothesis refuses).
usage: .venv/bin/python workshop/rounds/145/scholar_c2.py NRANDOM SEED"""
import os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from experimentalist_lemma import Alg, lhs_rhs

ab = {'a': (0, 1), 'b': (1, 0)}
for name, rels in [('I=(bab)', [{('b', 'a', 'b'): 1}]), ('I=(aba,bab)', [{('a', 'b', 'a'): 1}, {('b', 'a', 'b'): 1}])]:
    l, r, S, eii = lhs_rhs(Alg(2, ab, rels, 4), 0)
    print(f'2-cycle a:0->1, b:1->0, {name}, i=0: Hom={l} lemma={r} J={r - S} S={S} dim e_0Le_0={eii}')

nr, seed = int(sys.argv[1]), int(sys.argv[2])
rnd = random.Random(seed)
cnt = bad = suff = gap = cyc = 0
for t in range(nr):
    n = rnd.randint(2, 4)
    arr = {}
    for k in range(rnd.randint(n - 1, n + 2)):
        s, u = rnd.sample(range(n), 2)
        arr[f'x{k}'] = (s, u)
    N = rnd.randint(2, 4)
    A0 = Alg(n, arr, [], N)
    long = [q for q, s in A0.allp if 2 <= len(q) <= N - 1]
    rels = []
    for _ in range(rnd.randint(0, 2)):
        if long:
            p = rnd.choice(long)
            same = [q for q, s in A0.allp if len(q) >= 2 and q != p and q[0] and
                    arr[q[0]][0] == arr[p[0]][0] and arr[q[-1]][1] == arr[p[-1]][1]]
            if same and rnd.random() < 0.4:
                rels.append({p: 1, rnd.choice(same): -1})
            else:
                rels.append({p: 1})
    A = Alg(n, arr, rels, N)
    for v in range(n):
        if not any(s == v for s, _ in arr.values()):
            continue
        l, r, S, eii = lhs_rhs(A, v)
        cnt += 1; cyc += eii > 1
        if l != r:
            bad += 1; print('MISMATCH', n, arr, rels, N, v, l, r)
        if eii > 1 and S == 0:
            suff += 1
        if r - S == 0 and S > 0:
            gap += 1; print('J=0, S>0:', n, arr, rels, 'N =', N, 'i =', v, 'S =', S)
print(f'seed {seed}: {nr} algebras, {cnt} vertices with an out-arrow, {cyc} with e_iLe_i != k e_i; '
      f'{bad} L1 mismatches; {suff} with e_iLe_i != k e_i but S = 0; {gap} with J = 0 and S != 0')
