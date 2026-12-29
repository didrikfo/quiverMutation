"""Round 167 experimentalist, answer to the review (H-032 / T10).
  super N1 N2 M [STEP]  str(s^j | HH^*(A, S^{1-m})) = tr([S]^-g | K0), g = gcd(j, m), for m = 2..M and all j, on every STEP-th LNA of
                        length N1..N2 (the right side is round 162's chi, from the Cartan matrix alone).  Also: how many several-degree
                        columns there are, and in how many the upper degree is not a free F_p[Z/m]-module.
  key M NAME ...        the Coxeter key, and the even-minus-odd multiplicities it forces for m = 2..M
  cells N1 N2 M         positive control: products in cells (a,i) x (b,j) with i > a and j > b, one LNA (the least) per Coxeter key, a + b <= M
usage (repo root):  timeout 10m .venv/bin/python -W ignore workshop/rounds/167/experimentalist_supertrace.py MODE ..."""
import sys, time, collections
from math import gcd
sys.path.insert(0, 'workshop/rounds/167'); import experimentalist_prod as E
from quivermutation import coxeterTables as ct
X, P = E.X, E.P

def forced(L, m):
    """multiplicity of zeta^e in the virtual character: (1/m) sum_j zeta^{-ej} tr([S]^-gcd(j,m)), as an integer"""
    z = pow(E.ROOT, 420 // m, P); out = []
    for e in range(m):
        v = sum(pow(z, -e * j % m, P) * int(X.chi(L, gcd(j, m), 'ten')) for j in range(m)) * pow(m, -1, P) % P
        out.append(v - P if v > P // 2 else v)
    return tuple(out)

def supertrace(N1, N2, M, step=1):
    for N in range(N1, N2 + 1):
        t = time.time(); names = sorted(ct.lnaKeys(N))[::step]; tests = bad = multi = nonfree = 0; ex = []
        for r in names:
            L = X.LNA(r, N)
            for m in range(2, M + 1):
                h = E.rot(L, m); z = pow(E.ROOT, 420 // m, P)
                for j in range(m):
                    lhs = sum((-1) ** (g % 2) * x[e] * pow(z, e * j, P) for g, x in h.items() for e in range(m))
                    tests += 1; bad += (lhs - int(X.chi(L, gcd(j, m), 'ten'))) % P != 0
                if len(h) > 1:
                    multi += 1
                    if len(set(h[max(h)])) > 1: nonfree += 1; ex.append((X.dig(r), m, h))
        print(f"N={N} m<={M}: {len(names)} LNAs, {tests} traces, failures {bad}; several-degree columns {multi}, upper degree not free {nonfree} {ex[:2]} {time.time() - t:.0f}s", flush=True)

def key(M, names):
    for w in names:
        L = X.alg(w); print(w, 'key', ct.lnaKeys(L.n)[L.rl], 'forced', ' '.join(f"m{m}:{forced(L, m)}".replace(' ', '') for m in range(2, M + 1)), flush=True)

def cells(N1, N2, M):
    t = time.time(); C = collections.defaultdict(lambda: [0, 0]); first = {}; sig = collections.defaultdict(list); wit = {}; K = 0
    for N in range(N1, N2 + 1):
        reps = {}
        for r, k in sorted(ct.lnaKeys(N).items()): reps.setdefault(k, r)
        for r in reps.values():
            K += 1
            for (a, i, b, j), v in E.prod(X.LNA(r, N), M).items():
                sig[(a, i, b, j) + v[:3]].append(v[3:]); wit.setdefault((a, i, b, j) + v, X.dig(r))
                if i > a and j > b:
                    ty = (i - a, j - b); C[ty][v[3] > 0] += 1
                    if v[3] and (ty, a, b) not in first: first[ty, a, b] = f"{X.dig(r)} ({a},{i})x({b},{j}) {v[0]}x{v[1]}->{v[2]} rk{v[3]}"
        print(f"N<={N}: {K} LNAs; by (i-a, j-b), [rank 0, rank > 0]: {dict(C)} {time.time() - t:.0f}s", flush=True)
    for q in sorted(first): print('  first', first[q])
    rep = [v for v in sig.values() if len(v) > 1]
    print(f"signatures (a,i,b,j,dims), all cells: {len(sig)}; occurring more than once {len(rep)}; of these with two different rank data {sum(len(set(v)) > 1 for v in rep)}")
    for q, v in sorted(sig.items()):
        if len(set(v)) > 1: print('  varies:', q, [(x, v.count(x), wit[q + x]) for x in sorted(set(v))])

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'key': key(int(a[1]), a[2:])
    else: {'super': supertrace, 'cells': cells}[a[0]](*map(int, a[1:]))
