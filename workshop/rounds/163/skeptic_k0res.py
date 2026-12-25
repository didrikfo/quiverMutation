"""Round 163 skeptic: E-408's K0 two-factor test rebuilt without a Cartan matrix, an inverse or a matrix power.

nu acts on K0 by walking resolutions of interval modules.  A linear Nakayama algebra on 1 -> 2 -> ... -> n has
P_a = [a, U_a], I_b = [L_b, b]; the syzygy of the interval [a, b] is [b+1, U_a].  So S_i has a resolution by P_{a_k},
and nu P_a = I_a gives nu[S_i] = sum_k (-1)^k [I_{a_k}] in the basis of simples.  All tests are vectors pushed
through nu one step at a time (exact Python integers).
Built-in check: nu[P_a], extended linearly from the simples, must equal [I_a] for every a.

(p, q) stands for nu^p ~ [q], i.e. F = (-1)^q nu^p - 1.  Test: F'F[S_i] = 0.
Usage (repo root): .venv/bin/python workshop/rounds/163/skeptic_k0res.py six|controls|unique|neighbours|opposite
"""
import sys
from itertools import product as cart

SIX = {'N_14(7)': ('777777700000', (7, 8), (9, 10)), 'N_16(7)': ('77777777700000', (12, 14), (7, 8)),
       'N_17(6)': ('666666666660000', (4, 5), (18, 22)), '0033440400': ('0033440400', (5, 6), (9, 10)),
       '00334403330': ('00334403330', (5, 6), (7, 8)), '0044055000': ('0044055000', (5, 6), (9, 10))}

class Lna:
    def __init__(self, digits, plant=None):
        n = self.n = len(digits) + 2
        rel = [(i, i + int(d)) for i, d in enumerate(digits, 1) if d != '0']
        if any(b > n for _, b in rel): raise ValueError('relation leaves the quiver: ' + digits)
        self.U = [None] + [min([b - 1 for a, b in rel if a >= i], default=n) for i in range(1, n + 1)]
        self.L = [None] + [min(a for a in range(1, n + 1) if self.U[a] >= b) for b in range(1, n + 1)]
        self.col = []
        for i in range(1, n + 1):
            v, sign, a, b = [0] * n, 1, i, i
            while a <= b:
                for x in range(self.L[a], a + 1): v[x - 1] += sign
                a, b = b + 1, self.U[a]
                if plant == 'nosign': pass
                else: sign = -sign
                if plant == 'short' and a <= b and b == n: break      # drops a resolution's tail
            self.col.append(v)
        self.ok = all(self.nu(self.iv(a, self.U[a])) == self.iv(self.L[a], a) for a in range(1, n + 1))
    def iv(self, a, b): return [int(a <= x <= b) for x in range(1, self.n + 1)]
    def nu(self, v):
        return [sum(c * w[r] for c, w in zip(v, self.col) if c) for r in range(self.n)]
    def F(self, pq, v):
        w = v
        for _ in range(pq[0]): w = self.nu(w)
        s = -1 if pq[1] % 2 else 1
        return [s * x - y for x, y in zip(w, v)]
    def killed(self, *pairs):
        out = []
        for i in range(1, self.n + 1):
            v = self.iv(i, i)
            for pq in pairs: v = self.F(pq, v)
            if not any(v): out.append(i)
        return out

def six():
    tot = one = 0
    for name, (d, f, g) in SIX.items():
        A = Lna(d); assert A.ok
        b, x, y = A.killed(f, g), A.killed(f), A.killed(g)
        assert b == A.killed(g, f)
        tot += len(b); one += len(set(x) | set(y))
        print(f'{name:12} n={A.n} {f} x {g}: both {len(b)}/{A.n} | first alone {x} | second alone {y}')
    print(f'both factors: {tot}/84; one factor: {one}')

def controls():
    """planted NOs.  Truth sources: 'pair' = wrong pair at an algebra; 'algebra' = no pair can work (stated reason)."""
    print('-- wrong pairs at the six'); bad = 0; cnt = 0
    for name, (d, f, g) in SIX.items():
        A = Lna(d)
        pl = {'parity1': ((f[0], f[1] + 1), g), 'parity2': (f, (g[0], g[1] + 1)), 'first twice': (f, f), 'second twice': (g, g),
              'p+1': ((f[0] + 1, f[1]), g), "p'-1": (f, (g[0] - 1, g[1]))}
        if name == 'N_16(7)': pl['half'] = ((6, 7), g)
        if name == 'N_17(6)': pl['half'] = (f, (9, 11))
        r = {k: len(A.killed(*v)) for k, v in pl.items()}
        cnt += len(r); bad += sum(v == A.n for v in r.values()); print(f'{name:12} killed of {A.n}: {r}')
    print(f'plants wrongly passed: {bad} of {cnt}')
    print('-- algebras where NO is the truth for every pair')
    A = Lna('88888888000000')
    # irreducible non-cyclotomic chi (E-364): a periodic class would give a root of unity
    print('N_16(8) killed by (p,q)x(p2,q2), p,p2 <= 20, any parity:',
          max(len(A.killed((p, s), (r, t))) for p in range(1, 21) for r in range(p, 21) for s in (0, 1) for t in (0, 1)), 'at most')
    for d in ('240033030', '303304000', '303304002', '304040030', '040033030'):
        A = Lna(d)
        # u = nu^12 unipotent: any passing pair (p,p2) gives (u^m - 1)^2 = 0 for some m, hence (u - 1)^2 = 0
        lens = []
        for i in range(1, A.n + 1):
            v, k = A.iv(i, i), 0
            while any(v) and k <= A.n: v = A.F((12, 0), v); k += 1
            lens.append(k)
        print(f'{d}: least k with (nu^12 - 1)^k S_i = 0: {lens}; killed at k = 2: {sum(k <= 2 for k in lens)} of {A.n}')
    print('-- code plants (built-in nu P = I must fail)')
    for p in ('nosign', 'short'):
        print(p, {name: (Lna(d, p).ok, len(Lna(d, p).killed(f, g))) for name, (d, f, g) in SIX.items()})
    for d in ('66666666666000', '777777777000000'):
        try:
            A = Lna(d); f, g = SIX['N_17(6)'][1:]; print(d, 'at the N_17(6) pair:', len(A.killed(f, g)), 'of', A.n)
        except ValueError as e: print('refused:', e)

def unique():
    div = lambda a, b: b[0] % a[0] == 0 and (a[1] * (b[0] // a[0])) % 2 == b[1]      # x^p = (-1)^s divides x^p' = (-1)^s'
    for name, (d, f, g) in SIX.items():
        A = Lna(d); K = [(p, s) for p in range(1, 41) for s in (0, 1)]
        E = [A.iv(i, i) for i in range(1, A.n + 1)]; M = {}
        for i, v in enumerate(E):
            w = v
            for p in range(1, 41):
                w = A.nu(w); M.setdefault(p, []).append(w)
        def app(p, s, v):
            w = [sum(c * M[p][j][r] for j, c in enumerate(v) if c) for r in range(A.n)]
            return [(-x if s else x) - y for x, y in zip(w, v)]
        img = {k: [app(*k, v) for v in E] for k in K}
        zero = [k for k in K if not any(map(any, img[k]))]
        P = [(a, b) for i, a in enumerate(K) for b in K[i:] if not any(any(app(*b, v)) for v in img[a])]
        cand = [x for x in P if x[0] not in zero and x[1] not in zero]
        mini = [x for x in cand if not any(y != x and ((div(y[0], x[0]) and div(y[1], x[1])) or (div(y[0], x[1]) and div(y[1], x[0]))) for y in cand)]
        print(f'{name:12} pass {len(P)} of {len(K) * (len(K) + 1) // 2}; one factor 0 alone at p in {[k for k in zero]}; minimal (p, q mod 2): {mini}')

def neighbours():
    """how special is a pass?  every LNA whose string differs from the recorded one in one digit, at the recorded pair"""
    for name, (d, f, g) in SIX.items():
        full = some = tot = 0; who = []
        seen = {tuple(Lna(d).U[1:])}
        for i, c in cart(range(len(d)), '023456789'):
            e = d[:i] + c + d[i + 1:]
            try: A = Lna(e)
            except ValueError: continue
            if tuple(A.U[1:]) in seen: continue                            # same algebra written differently
            seen.add(tuple(A.U[1:])); tot += 1
            k = len(A.killed(f, g)); full += k == A.n; some += 0 < k < A.n
            if k == A.n: who.append(e)
        print(f'{name:12} one-digit neighbours {tot}: all simples pass {full} {who}, some pass {some}, none {tot - full - some}')

def opposite():
    for name, (d, f, g) in SIX.items():
        n = len(d) + 2; e = ['0'] * (n - 2)
        for i, c in enumerate(d, 1):
            if c != '0': e[n + 1 - i - int(c) - 1] = c
        A = Lna(''.join(e)); assert A.ok
        print(f"{name:12} opposite {''.join(e)}: both {len(A.killed(f, g))}/{n}, first {A.killed(f)}, second {A.killed(g)}")

{'six': six, 'controls': controls, 'unique': unique, 'neighbours': neighbours, 'opposite': opposite}[sys.argv[1]]()
