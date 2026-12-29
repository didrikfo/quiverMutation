"""H-010 round 167: the end discriminant  D(row) = chi_10 chi_01 - chi_00 chi_11  (chi_{p,q} = Coxeter polynomial det(xC^T + C) of the row
padded by p, q free vertices), normalised Delta = D / x^(n+1) (= 1 without relations).  An interior tilting sequence preserves all chi_{p,q}, hence Delta.  Exact, over Z[x].
A block = maximal run of consecutive relations overlapping in >= 2 arrows.
  maverick_disc.py glue N      Delta(row) = product of Delta(block) for every row on n <= N vertices (planted error: cut inside a block)
  maverick_disc.py pairs L     every pair (l1, l2 <= L), overlap m >= 2: Delta = closed form; is it a product of cyclotomics with Delta(1) != 0?
                               (the same test on overlap 1 and on all almost separate rows n <= 9 must say yes)
  maverick_disc.py census N    rows of max overlap >= 2 on N vertices by block sizes: how many pass that test (= not excluded), and how many
                               share the finer E-412 invariant Q with an almost separate row (must be none of the excluded ones)
  maverick_disc.py cells "s,l:s,l;..."   the test on single cells
  maverick_disc.py links N K   every interior tilting link (E-412 walker) keeps Delta; how many end-moving links change it"""
import sys, time
import sympy as sp
from collections import Counter
from functools import lru_cache
sys.path.insert(0, "workshop/rounds/163"); sys.path.insert(0, ".")
import maverick_marked as mm
from sympy.polys.matrices import DomainMatrix
x = sp.symbols("x"); t0 = time.time()

def chi(r):                                       # r = relation lengths of vertices 1..n-2
    n = len(r) + 2; C = [[0] * n for _ in range(n)]; last = n
    for i in range(n, 0, -1):
        if i <= n - 2 and r[i - 1]: last = min(last, i + r[i - 1] - 1)
        for j in range(i, last + 1): C[i - 1][j - 1] = 1
    M = DomainMatrix(C, (n, n), sp.ZZ); T = M.transpose().convert_to(sp.QQ).inv() * M.convert_to(sp.QQ)
    return sp.Poly([int(v) for v in (-T).charpoly()], x)
@lru_cache(None)
def delta(r):
    """(D / x^k with k maximal, k - n - 1)"""
    f = {(p, q): chi((0,) * p + r + (0,) * q) for p, q in mm.PADS}
    D = f[1, 0] * f[0, 1] - f[0, 0] * f[1, 1]
    if D.is_zero: return D, 0
    k = min(m for (m,), _ in D.terms()); return D.quo(sp.Poly(x ** k, x)), k - len(r) - 3
def rels(r): return [(i + 1, l) for i, l in enumerate(r) if l]
def blocks(r, cut=2):
    B = []
    for s, l in rels(r):
        if B and B[-1][-1][0] + B[-1][-1][1] - s >= cut: B[-1].append((s, l))
        else: B.append([(s, l)])
    return B
def row(b):                                       # a block on its own, on its minimal span with one free vertex on each side
    lo = b[0][0]; n = b[-1][0] + b[-1][1] - lo + 3; r = [0] * (n - 2)
    for s, l in b: r[s - lo + 1] = l
    return tuple(r)
@lru_cache(None)
def cyclo(D):                                     # product of cyclotomic polynomials, nonzero at 1 ?
    if D.is_zero or D.eval(1) == 0: return False
    return all(f.is_cyclotomic for f, _ in D.factor_list()[1])
def prod(B):
    P, k = sp.Poly(1, x), 0
    for b in B: d, e = delta(row(b)); P, k = P * d, k + e
    return P, k
def closed(a, d, m):                              # -x G1 G2 / (x-1)^4 = -(ad - bc)(x-1)^2 up to a power of x
    g = lambda e: sum(c * x ** k for k, c in e)
    s = a + d; G1 = g([(s + m, -1), (s + m - 1, 1), (s + 1, 1), (a, -1), (d, -1), (0, 1)])
    G2 = g([(s + m, 1), (a + m, -1), (d + m, -1), (m - 1, 1), (1, 1), (0, -1)])
    q, r = sp.div(sp.Poly(G1 * G2, x), sp.Poly((x - 1) ** 4, x)); assert r.is_zero; return q
def strip(p): return p if p.is_zero else p.quo(sp.Poly(x ** min(m for (m,), _ in p.terms()), x))

if __name__ == "__main__":
    mode = sys.argv[1]
    lna = lambda n, **k: [tuple(int(v) for v in r[:-1]) for r in mm.rows(n, **k)]
    if mode == "glue":
        for n in range(4, int(sys.argv[2]) + 1):
            bad = tot = multi = pl = plt = 0
            for r in lna(n):
                d = delta(r); B = blocks(r); tot += 1; multi += len(B) > 1; bad += d != prod(B)
                if max(map(len, B), default=0) > 1: plt += 1; pl += d != prod([[c] for c in rels(r)])
            print("n", n, "rows", tot, "with >= 2 blocks", multi, "| failures", bad, "| planted (cut everywhere) caught", pl, "of", plt, round(time.time() - t0, 1), flush=True)
    elif mode == "pairs":
        L = int(sys.argv[2]); c = Counter(); zero = []
        for l1 in range(2, L + 1):
            for l2 in range(2, L + 1):
                for m in range(1, min(l1, l2)):
                    a, d = l1 - m, l2 - m; D = delta(row([(1, l1), (1 + a, l2)]))[0]; k = "m = 1" if m == 1 else "m >= 2"
                    c[k, "pairs"] += 1; c[k, "closed form wrong"] += strip(closed(a, d, m)) != D; c[k, "Delta(1) wrong"] += D.eval(1) != (a * d - m + 1) ** 2
                    c[k, "passes (not excluded)"] += cyclo(D)
                    if D.is_zero or D.eval(1) == 0: zero.append((l1, l2, m)); assert min(a, d) == 0 or (a * d == m - 1)
        print({" ".join(k): v for k, v in c.items()}, "| Delta(1) = 0 at", zero[:8], len(zero), round(time.time() - t0, 1))
        for n in range(4, 10):
            R = lna(n, cap=1); q = lambda j: sp.Poly(sum(x ** i for i in range(j)), x); bad = 0
            for r in R:
                P = sp.Poly(1, x)
                for s, l in rels(r): P = P * q(l - 1) ** 2
                bad += delta(r) != (P, sum(2 - l for s, l in rels(r)))
            print("almost separate n", n, "rows", len(R), "pass", sum(cyclo(delta(r)[0]) for r in R), "| Delta != prod [l-1]^2:", bad, flush=True)
    elif mode == "census":
        n = int(sys.argv[2]); c = Counter(); ex = {}; S = {tuple(q) for q in mm.Q(mm.rows(n, 1, 3)).tolist()}   # E-412's Q
        for r in lna(n):
            B = blocks(r); w = max(map(len, B), default=0)
            if w < 2: continue
            k = "some block is a pair" if any(len(b) == 2 for b in B) else "all long blocks have >= 3 relations"
            ok = cyclo(prod(B)[0]); c[k, ok] += 1; c[k, ok, tuple(mm.Q([list(r) + [0]]).tolist()[0]) in S] += 1
            if ok: ex.setdefault(k, []).append(mm.name(r))
        print("n", n, {k + (": passes" if o else ": excluded"): v for (k, o, *z), v in c.items() if not z}, "| share Q with an almost separate row:", {("passes" if z[1] else "excluded"): sum(v for k, v in c.items() if k[1:] == (z[1], True)) for z in c}, {k: v[:8] for k, v in ex.items()}, round(time.time() - t0, 1), flush=True)
    elif mode == "cells":
        for s in sys.argv[2].split(";"):
            r = row(mm.parse(s)); D = delta(r)[0]; print(s, "blocks", [len(b) for b in blocks(r)], "Delta =", sp.factor(D.as_expr()), "->", "not excluded" if cyclo(D) else "NEVER almost separate")
    elif mode == "links":
        import maverick_link as ml
        N, k = int(sys.argv[2]), int(sys.argv[3]); keep = [0, 0]; lose = [0, 0]
        for r in lna(N):
            _, a, b, _ = ml.links((r, k, True)); d = delta(r); f = lambda s: delta(tuple(map(int, s)))
            for s in a: keep[0] += 1; keep[1] += f(s) != d
            for s in b: lose[0] += 1; lose[1] += f(s) != d
        print("n", N, "K", k, "interior tilting links", keep[0], "Delta changed", keep[1], "| end-moving links", lose[0], "Delta changed", lose[1], round(time.time() - t0, 1))
