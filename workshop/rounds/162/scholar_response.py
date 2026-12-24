"""Round 162 scholar, answer to the referee: (a) best offsets of the heart scan read from scholar_heart.out;
(b) SNF(S) and q_S (S = C + C^T) on all LNAs of the n = 9 F-010 key group.
usage (repo root): timeout 5m .venv/bin/python workshop/rounds/162/scholar_response.py"""
import re, itertools
from collections import defaultdict, Counter
from fractions import Fraction as F
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
lo, hi, cert = defaultdict(list), Counter(), 0
for l in open("workshop/rounds/162/scholar_heart.out"):
    m = re.match(r"\s+(\d+) lo offset \[\S+, (\S+)\] best a=(\d+).*hi offset \[(\S+), \S+\] best a=(\d+)", l)
    if m: lo[F(m[2])].append((m[1], int(m[3]))); hi[m[4], int(m[5])] += 1; cert += "CERT" in l
    else: assert l.startswith("REL"), l
print("hearts %d, certificates %d, hi (offset, a): %s" % (sum(map(len, lo.values())), cert, dict(hi)))
for v in sorted(lo, reverse=True)[:3]: print("  lo offset %s at %d LNAs, a in %s, first %s" % (v, len(lo[v]), sorted({a for _, a in lo[v]}), lo[v][0][0]))
print("  0044055000:", [str(v) for v in lo if "0044055000" in dict(lo[v])])

def cartan(rel):
    r = [int(c) for c in rel]; n = len(r) + 2
    e = [min([n] + [j + r[j - 1] - 1 for j in range(i, n - 1) if r[j - 1]]) for i in range(1, n + 1)]
    return e
def allU(n):
    def rec(M):
        i = len(M) + 1
        if i > n: yield tuple(M); return
        for m in range(max(min(i + 1, n), M[-1] if M else 0), n + 1): yield from rec(M + [m])
    yield from rec([])
def mat(U): n = len(U); return Matrix(n, n, lambda i, j: 1 if int(i) <= int(j) < U[int(i)] else 0)
def key(U):
    C = mat(U); T = C.inv().T * C; X = T; out = []
    for _ in U: out.append(X.trace()); X = X * T
    return tuple(out)
def disc(U):
    """SNF(S) and the values q_S(x) = x^T S^-1 x mod 2 over the whole discriminant group Z^n / S Z^n"""
    S = mat(U); S = S + S.T; n = S.rows; D = smith_normal_form(S, domain=ZZ); I = S.inv(); N = abs(S.det())
    seen, todo = {}, [Matrix([0] * n)]
    cls = lambda x: tuple(c % 1 for c in I * x)
    seen[cls(todo[0])] = todo[0]
    while todo:
        x = todo.pop()
        for i in range(n):
            y = x.copy(); y[i] += 1
            if cls(y) not in seen: seen[cls(y)] = y; todo.append(y)
    assert len(seen) == N
    return tuple(sorted(abs(D[i, i]) for i in range(n))), tuple(sorted(Counter(str((x.T * I * x)[0] % 2) for x in seen.values()).items()))
named = {tuple(cartan(r)): r for r in ("3060000", "3304000", "2400230")}
k0 = key(tuple(cartan("3060000"))); out = defaultdict(list)
for U in allU(9):
    if key(U) == k0: out[disc(U)].append(U)
print("F-010 group: %d LNAs; key traces %s" % (sum(map(len, out.values())), list(map(int, k0))))
for (s, q), g in out.items(): print("  %d LNAs, SNF(S) %s, holds %s, q_S values %s" % (len(g), list(map(int, s)), [named[U] for U in g if U in named], dict(q)))
