"""H-010 round 171: the end factor beta (Delta = beta(x) beta(1/x), E-426) of a row with ANY number r of relations as one r x r determinant.
Relations s_k -> t_k, k = 1..r, s and t increasing.  Put y = 1/x, a_1 = 0, unknowns b_2, ..., b_{r+1}, b_1 = 0, and
   S_{s_1} = 0,   S_i = y S_{i-1} - y b_f(i) + a_g(i)  (i > s_1),   f(i) = first k with s_k >= i (r+1 if none),  g(i) = last k with t_k <= i (term absent if none),
   a_k = S_{s_k}.    RULE:  beta = unit * det( [b_j] (S_{t_k - 1} - b_k) ), k = 1..r, j = 2..r+1, unit = +- a power of x.
The term a_g(i) ("feedback") is 0 for r <= 2, so the pair formula of F-062 never sees it.
  maverick_rule.py check N      the rule against det(x C^T + C) minors of the padded Cartan matrix, every row n <= N; planted error = no feedback
  maverick_rule.py census R L   blocks of R relations of length <= L: excluded (beta(1) = 0 / a non-cyclotomic factor / Phi_d count) or not
  maverick_rule.py rows N       rows on N vertices with max overlap >= 2, by their longest block: excluded or not, and the rows not excluded;
                                how many verdicts the planted rule (no feedback) gets different; n <= 10
  maverick_rule.py family L     every block of three, lengths <= L: not excluded iff in the list `family` (u, m, q, w) below, with that k"""
import sys, itertools
from collections import Counter, defaultdict
from functools import lru_cache
import sympy as sp
def trim(p):
    while p and p[-1] == 0: p.pop()
    return p
def add(p, q, c=1):
    r = [0] * max(len(p), len(q))
    for i, u in enumerate(p): r[i] += u
    for i, u in enumerate(q): r[i] += c * u
    return trim(r)
def mul(p, q):
    if not p or not q: return []
    r = [0] * (len(p) + len(q) - 1)
    for i, u in enumerate(p):
        if u:
            for j, v in enumerate(q): r[i + j] += u * v
    return trim(r)
def det(M):
    n = len(M)
    if n == 0: return [1]
    if n == 1: return list(M[0][0])
    out = []
    for j in range(n):
        if M[0][j]:
            out = add(out, mul(M[0][j], det([row[:j] + row[j+1:] for row in M[1:]])), (-1) ** j)
    return out
def norm(p):                                   # up to +- x^k
    p = list(p)
    while p and p[0] == 0: p.pop(0)
    trim(p)
    return tuple(-u for u in p) if p and p[0] < 0 else tuple(p)
def ruleBeta(rel, feedback=True):
    r = len(rel); s = [u for u, v in rel]; t = [v for u, v in rel]
    if r == 0: return (1,)
    S = {s[0]: [[] for _ in range(r + 2)]}      # S[i][j] = coefficient (polynomial in y) of b_j
    for i in range(s[0] + 1, t[-1]):
        f = next((k + 1 for k in range(r) if s[k] >= i), r + 1)
        g = max((k + 1 for k in range(r) if t[k] <= i), default=0)
        cur = [[0] + c if c else [] for c in S[i - 1]]
        cur[f] = add(cur[f], [0, -1])
        if g and feedback: cur = [add(c, d) for c, d in zip(cur, S[s[g - 1]])]
        S[i] = cur
    M = []
    for k in range(r):
        row = [list(S[t[k] - 1][j]) for j in range(2, r + 2)]
        if k >= 1: row[k - 1] = add(row[k - 1], [-1])
        M.append(row)
    return norm(det(M)[::-1])
def rels(row): return [(i + 1, i + 1 + int(c)) for i, c in enumerate(row) if c != "0"]
def rows(n):
    def rec(i, last):
        if i == n - 1: yield ""; return
        for l in [0] + [l for l in range(2, n - i + 1) if i + l > last]:
            for rest in rec(i + 1, i + l if l else last): yield str(l) + rest
    yield from rec(1, 0)
def trueBeta(n, rel):                          # minor of x C^T + C, C the Cartan matrix of the row padded by one vertex on each side; exact, by interpolation
    N = n + 2
    C = [[int(i <= j and not any(i <= s and t <= j for s, t in rel)) for j in range(N)] for i in range(N)]
    from sympy.polys.matrices import DomainMatrix
    vals = []
    for v in range(N + 1):
        A = DomainMatrix([[sp.QQ(v * C[j][i] + C[i][j]) for j in range(1, N)] for i in range(N - 1)], (N - 1, N - 1), sp.QQ)
        vals.append((v, sp.Integer(int(A.det()))))
    X = sp.Symbol("x"); p = sp.Poly(sp.interpolate(vals, X), X)
    return norm([int(c) for c in p.all_coeffs()[::-1]])
def blocks(rel):
    out = []
    for q in rel:
        if out and out[-1][-1][1] - q[0] >= 2: out[-1].append(q)
        else: out.append([q])
    return out
@lru_cache(None)
def phi(d): return [int(c) for c in sp.Poly(sp.cyclotomic_poly(d, sp.Symbol("x"))).all_coeffs()[::-1]]
def cyc(p):                                    # ({d: multiplicity}, leftover), p monic up to sign at the bottom
    p = list(p); out = Counter(); d = 1
    while len(p) > 1 and d <= 6 * len(p) + 30:
        q = phi(d)
        while len(q) <= len(p):
            rem = list(p); quo = [0] * (len(p) - len(q) + 1)
            for i in range(len(quo) - 1, -1, -1):
                c = rem[i + len(q) - 1]; quo[i] = c
                if c:
                    for j, u in enumerate(q): rem[i + j] -= c * u
            if any(rem): break
            p = quo; out[d] += 1
        d += 1
    return dict(out), tuple(p)
def asProduct(f):                              # f = {d: mult} as a product of [k] = prod_{1 != d | k} Phi_d, or None (greedy from the largest d: forced)
    f = {d: m for d, m in f.items() if m}; ks = []
    while f:
        k = max(f); ks.append(k)
        for d in sp.divisors(k)[1:]:
            if not f.get(d): return None
            f[d] -= 1
            if not f[d]: del f[d]
    return tuple(ks)
def verdict(beta):
    if sum(beta) == 0: return "beta(1)=0", None
    f, left = cyc(beta)
    if len(left) > 1: return "non-cyclotomic", None
    ks = asProduct(f)
    return ("not a product of [k]", None) if ks is None else ("NOT EXCLUDED", ks)
def triples(R, L):
    def rec(cur):
        if len(cur) == R: yield tuple(cur); return
        s, t = cur[-1]
        for s2 in range(s + 1, t - 1):
            for t2 in range(t + 1, s2 + L + 1): yield from rec(cur + [(s2, t2)])
    for l in range(2, L + 1): yield from rec([(1, 1 + l)])
def family(b):                                  # u = s2-s1, m = overlap(1,2), q = overlap(2,3), w = t3-t2; needs t1 - s3 = 1
    (s1, t1), (s2, t2), (s3, t3) = b; u, m, q, w = s2 - s1, t1 - s2, t2 - s3, t3 - t2; out = set()
    if t1 - s3 != 1: return out
    if u == w == 1: out.add(m + q - 2)
    if u == 1 and q == 2: out.add(m)
    if w == 1 and m == 2: out.add(q)
    if (u, m, w) == (1, 2, 2) or (w, q, u) == (1, 2, 2) or (u, q, w) == (1, 3, 2) or (w, m, u) == (1, 3, 2): out.add(2)
    return out
def name(b): return " ".join(f"({s},{t-s})" for s, t in b)
if __name__ == "__main__":
    what, *a = sys.argv[1:]
    if what == "check":
        for n in range(4, int(a[0]) + 1):
            c = defaultdict(Counter)
            for row in rows(n):
                rel = rels(row); T = trueBeta(n, rel); r = max([len(b) for b in blocks(rel)], default=0)
                P = (1,)
                for b in blocks(rel): P = tuple(mul(list(P), list(ruleBeta(b))))
                c[r].update(rows=1, ruleFails=ruleBeta(rel) != T, blockProductFails=norm(P) != T, plantedFails=ruleBeta(rel, False) != T)
            for r in sorted(c): print(f"n={n} longest block {r}: {dict(c[r])}", flush=True)
    if what == "census":
        R, L = int(a[0]), int(a[1]); c = Counter(); hit = []
        for b in triples(R, L):
            v, ks = verdict(ruleBeta(b)); c[v] += 1
            if ks is not None: hit.append((b, ks))
        print(f"blocks of {R}, lengths <= {L}:", dict(c))
        for b, ks in hit[:int(a[2]) if len(a) > 2 else 400]:
            print("  ", name(b), "overlaps", [b[i][1] - b[i+1][0] for i in range(R - 1)], "t1-s_last", b[0][1] - b[-1][0], "beta = prod [k], k =", ks)
    if what == "rows":
        n = int(a[0]); c = defaultdict(Counter); L = []; plant = Counter()
        for row in rows(n):
            rel = rels(row); r = max([len(b) for b in blocks(rel)], default=0)
            if r < 2: continue
            v, ks = verdict(ruleBeta(rel)); c[r][v] += 1
            if ks is not None: L.append(row)
            pv = verdict(ruleBeta(rel, False))[1]; plant[(r, "planted rule gives the other verdict")] += (pv is None) != (ks is None)
        for r in sorted(c): print(f"n={n} longest block {r}: {dict(c[r])}")
        print(dict(plant)); print(len(L), "not excluded:", ",".join(L))
    if what == "family":
        c = Counter()
        for b in triples(3, int(a[0])):
            ks = verdict(ruleBeta(b))[1]; F = family(b); c["blocks"] += 1; c["not excluded"] += ks is not None
            c["family wrong"] += (F != set(ks)) if ks else bool(F)
        print("L =", a[0], dict(c))
    if what == "miss":                         # the rows that the rule lets through but E-412's finer invariant Q excludes
        sys.path.insert(0, "workshop/rounds/163"); import maverick_marked as mm
        n = int(a[0]); S = {tuple(q) for q in mm.Q(mm.rows(n, 1, 3)).tolist()}; as_ = Counter(); free = []
        for row in rows(n):
            rel = rels(row); r = max([len(b) for b in blocks(rel)], default=0)
            if r < 2: as_[tuple(sorted(l - 1 for s, t in rel for l in [t - s] if l > 2))] += 1
            else:
                ks = verdict(ruleBeta(rel))[1]
                if ks is not None: free.append((row, tuple(sorted(ks))))
        R = mm.Q([[int(c) for c in row] + [0] for row, _ in free]).tolist()
        for (row, ks), q in zip(free, R):
            if tuple(q) not in S: print("missed:", row, [name(b) for b in blocks(rels(row))], "k =", ks, "almost separate rows with that beta on n vertices:", as_[ks])
        print("n =", n, "not excluded", len(free), "of these excluded by Q", sum(tuple(q) not in S for q in R))
