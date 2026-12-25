"""Round 163 skeptic, answers to the referee.
order: least m with nu^m = +-1 on K0 at the six; truth of the 38 wrong pairs from chi alone (rad chi | f g ?), against the simples
deep:  first returns of all uniserials at the six, search depth 2 max(p + q)
back:  recorded uniserial returns kept by each one-digit neighbour that passes the K0 pair
two:   neighbours at most two digits away: pass against same chi
Usage (repo root): .venv/bin/python workshop/rounds/163/skeptic_resp.py order|deep|back|two"""
import os, sys
from itertools import combinations
import sympy as sp
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1]; sys.argv = ['x', 'none']
exec(compile(open(os.path.join(H, 'skeptic_k0res.py')).read().rsplit('\n{', 1)[0], 'skeptic_k0res', 'exec'))
sys.path.insert(0, os.path.join(H, '../159')); import skeptic_nu3 as nu3
x = sp.Symbol('x')
def chi(A): return sp.Matrix(A.col).charpoly(x)                 # of nu on K0
def neigh(d, k):
    seen = {tuple(Lna(d).U[1:])}
    for r in range(1, k + 1):
        for pos in combinations(range(len(d)), r):
            for cs in cart('023456789', repeat=r):
                e = list(d)
                for i, c in zip(pos, cs): e[i] = c
                try: A = Lna(''.join(e))
                except ValueError: continue
                if tuple(A.U[1:]) not in seen: seen.add(tuple(A.U[1:])); yield ''.join(e), A
def table(d, depth):
    alg = nu3.Alg(d); assert not nu3.builtin(alg); R = {}; st = {}
    for _, a, b in nu3.objects(alg, 'U'):
        res = nu3.first_return(alg, a, b, depth, 4000); st[res[3]] = st.get(res[3], 0) + 1
        if res[0]: R[a, b] = res[0]
    return R, st
if mode == 'order':
    tot = agree = no = 0
    for name, (d, f, g) in SIX.items():
        A = Lna(d); E = [A.iv(i, i) for i in range(1, A.n + 1)]; W = E; m = 0
        while m < 2000:
            W = [A.nu(w) for w in W]; m += 1
            s = 1 if W == E else -1 if W == [[-c for c in e] for e in E] else 0
            if s: break
        assert s, 'no finite order found'
        rad = sp.Poly(1, x)
        for h, _ in chi(A).factor_list()[1]: rad *= h
        F = lambda pq: sp.Poly((-1) ** pq[1] * x ** pq[0] - 1, x)
        dv = lambda a, b: (F(a) * F(b)).rem(rad).is_zero
        W = [((f[0], f[1] + 1), g), (f, (g[0], g[1] + 1)), (f, f), (g, g), ((f[0] + 1, f[1]), g), (f, (g[0] - 1, g[1]))]
        if name == 'N_16(7)': W.append(((6, 7), g))
        if name == 'N_17(6)': W.append((f, (9, 11)))
        t = [dv(*w) for w in W]; tot += len(W); no += t.count(False)
        agree += sum(a == (len(A.killed(*w)) == A.n) for a, w in zip(t, W))
        print(f'{name:12} nu^{m} = {s:+d}, no smaller power is +-1; rad chi divides the recorded pair: {dv(f, g)}; wrong pairs divided: {sum(t)} of {len(t)}')
    print(f'wrong pairs {tot}: chi says NO at {no}; chi and the simples agree at {agree}')
elif mode == 'deep':
    for name, (d, f, g) in SIX.items():
        R, st = table(d, 2 * max(sum(f), sum(g))); print(f'{name:12} depth {2 * max(sum(f), sum(g))}: returns {len(R)}, pairs {sorted(set(R.values()))}; how the searches ended {st}')
elif mode == 'back':
    n = caught = 0
    for name, (d, f, g) in SIX.items():
        A0 = Lna(d); dep = max(sum(f), sum(g)); R0, _ = table(d, dep)
        for e, A in neigh(d, 1):
            if len(A.killed(f, g)) < A.n: continue
            R, _ = table(e, dep); kept = sum(R.get(k) == v for k, v in R0.items()); n += 1; caught += kept < len(R0)
            same = (A.killed(f), A.killed(g)) == (A0.killed(f), A0.killed(g))
            print(f'{name:12} {e} same K0 lists {same!s:5} | kept {kept} of {len(R0)} | own returns {len(R)} | identical table {R == R0}', flush=True)
    print(f'{n} passing neighbours, caught by the full list of recorded returns: {caught}')
else:
    T = P = S = B = 0
    for name, (d, f, g) in SIX.items():
        ref = chi(Lna(d)); t = p = s = b = 0
        for e, A in neigh(d, 2):
            q = chi(A) == ref; k = len(A.killed(f, g)) == A.n; t += 1; p += k; s += q; b += k and q
        print(f'{name:12} neighbours {t}: pass {p}, same chi {s}, both {b}', flush=True); T += t; P += p; S += s; B += b
    print(f'total {T}: pass {P}, same chi {S}, both {B}')
