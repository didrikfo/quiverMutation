"""Round 159 skeptic: a THIRD nu code for linear Nakayama algebras, via Happel's embedding (no complexes at all).

Method.  A = kA_n/I linear Nakayama, finite gl.dim, so Happel: D^b(mod A) ~ stmod(A^), A^ the repetitive algebra
  A^ = (+)_k (A_k (+) DA_k),  DA_k an A_k-A_{k-1} bimodule, DA.DA = 0.  The embedding sends an A-module to itself in
  copy 0; [1] <-> Omega^{-1}; the Serre functor of stmod of a self-injective (Frobenius) category is Omega o nu_{A^},
  and nu_{A^} is the copy shift (Hughes-Waschbuesch).  An equivalence commutes with Serre functors, so
      Omega^j M ~ (M moved DOWN c copies) in stmod  <=>  nu^c X ~ X[j - c] in D^b(A).
  We compute syzygies Omega (projective cover kernels) of right A^-modules, vertexwise linear algebra mod p.
  Modules are representations: arrows (v,k)->(v+1,k) and connecting maps d(s,t,k): (t,k)->(s,k-1) for the maximal
  paths s->t of A (they generate DA as a bimodule).  P^_(i,k) = e_(i,k) A^ is built from structure constants:
  basis p(i,v,k) (i<=v<=U_i) and d(s,i,k) (L_i<=s<=i).  Shares no code with maverick_bimod / scholar / maverick_nu2.
Certificate.  A return is EXACT: Omega^j M must be supported in one copy, with the interval dimension vector of the
  uniserial X and every arrow inside the interval nonzero (=> the module IS that uniserial; no dimension-only test).
  Two objects with different slopes (j-c)/c exclude nu^a ~ [b] (a c d' = ... : b/a would equal both slopes).
Checks: every projective-cover map is asserted surjective and a module map (phi(b.g) = phi(b).g for every basis
  element b and generator g); built-in: Omega(P_i in copy 1) ~ I_i in copy 0 for all i (nu P_i = I_i).
Plants: --plant=noDA (A^ := copies of A), --plant=scale|scalemid (d.p product coefficient 2 at vertex 1|7),
  --plant=scalepd (p.d coefficient 2 on every link p(a,t).d(s,t) with t < U_a: the cycles of P^), --plant=up
  (look for returns moved UP; built-in check done in the wrong direction), --plant=trunc (DA-part of P^_(i,k) one
  vertex short: I_i taken as [L_i + 1, i]), --plant=dropgen (one connecting generator d(s,t) left out).
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/159/skeptic_nu3.py REL [objs] [--prime p] [--J 320]
  [--cap 4000] [--plant=...]   REL = relation-length digits (n = len + 2, as in the record); objs = U (all
  uniserials, default), SP (simples + projectives), or a list like S5,P2,U3-6.
"""
import sys, time
from fractions import Fraction
import numpy as np

PR = 1000003
PLANT = None

# ---------------- linear algebra mod PR (entries < 2^20, int64 safe for these sizes) ----------------
def red(M): return np.asarray(M, dtype=np.int64) % PR

def mm(A, B):
    if A.shape[1] == 0: return np.zeros((A.shape[0], B.shape[1]), dtype=np.int64)
    if PR < 2 ** 21 and A.shape[1] < 4000: return (A @ B) % PR
    return (A.astype(object) @ B.astype(object) % PR).astype(np.int64)

def rref(M):
    M = red(M).copy(); r, c = M.shape; piv = []; row = 0
    for col in range(c):
        if row >= r: break
        nz = np.nonzero(M[row:, col])[0]
        if not len(nz): continue
        k = row + nz[0]
        if k != row: M[[row, k]] = M[[k, row]]
        M[row] = (M[row] * pow(int(M[row, col]), PR - 2, PR)) % PR
        for o in np.nonzero(M[:, col])[0]:
            if o != row: M[o] = (M[o] - M[o, col] * M[row]) % PR
        piv.append(col); row += 1
    return M[:row], piv

def nullspace(M, ncols):
    """columns spanning {x : M x = 0}"""
    if M.shape[0] == 0: return np.eye(ncols, dtype=np.int64)
    R, piv = rref(M); free = [j for j in range(ncols) if j not in piv]
    N = np.zeros((ncols, len(free)), dtype=np.int64)
    for a, f in enumerate(free):
        N[f, a] = 1
        for i, pc in enumerate(piv): N[pc, a] = (-R[i, f]) % PR
    return N

def complement(R, d):
    """standard basis vectors completing the column span of R (d x r) to k^d"""
    if R.shape[1] == 0: return list(range(d))
    _, piv = rref(R.T); return [j for j in range(d) if j not in piv]

def solve(B, Y):
    """X with B X = Y, B of full column rank (asserted exact)"""
    if B.shape[1] == 0:
        assert not red(Y).any(); return np.zeros((0, Y.shape[1]), dtype=np.int64)
    R, piv = rref(np.hstack([B, Y])); k = B.shape[1]
    assert piv[:k] == list(range(k)) and all(p < k for p in piv), "not in span"
    return R[:k, k:]

# ---------------- the algebra ----------------
class Alg:
    def __init__(self, rel):
        r = [int(c) for c in rel]; n = len(r) + 2; self.n = n
        U = {}
        for i in range(1, n + 1):
            u = n
            for j in range(i, n + 1):
                if j <= len(r) and r[j - 1] > 0: u = min(u, j + r[j - 1] - 1)
            U[i] = u
        self.U = U
        self.L = {a: min(s for s in range(1, a + 1) if U[s] >= a) for a in range(1, n + 1)}
        assert all(U[i] >= i + 1 for i in range(1, n)), "arrow killed"
        self.maxp = [(s, U[s]) for s in range(1, n + 1) if self.L[U[s]] == s]   # maximal paths s -> t
        self.maxp_of = {}   # for (s,i): the maximal path (s0,t) with s0<=s<=i<=t used to factor d(s,i)
        for s in range(1, n + 1):
            t = U[s]; s0 = self.L[t]; assert (s0, t) in self.maxp
            self.maxp_of[s] = (s0, t)

    # basis elements: ('p', a, b, k) path a->b in copy k ; ('d', s, t, k): dual of p_{s,t}, from (t,k) to (s,k-1)
    def start(self, b): return (b[1], b[3]) if b[0] == 'p' else (b[2], b[3])
    def end(self, b): return (b[2], b[3]) if b[0] == 'p' else (b[1], b[3] - 1)

    def mult(self, x, y):
        """(coefficient, basis element) of x*y (left factor first), or None"""
        U = self.U
        if x[0] == 'p' and y[0] == 'p':
            _, a, b, k = x; _, c, d, k2 = y
            return (1, ('p', a, d, k)) if (k2 == k and b == c and d <= U[a]) else None
        if x[0] == 'p' and y[0] == 'd':
            _, a, b, k = x; _, s, t, k2 = y
            if k2 == k and b == t and s <= a:
                return (2 if (PLANT == 'scalepd' and t < U[a]) else 1, ('d', s, a, k))
            return None
        if x[0] == 'd' and y[0] == 'p':
            _, s, t, k = x; _, c, d, k2 = y
            if k2 == k - 1 and c == s and d <= t:
                coef = 2 if ((PLANT == 'scale' and c == 1 and d == 2) or (PLANT == 'scalemid' and c == 7 and d == 8)) else 1
                return (coef, ('d', d, t, k))
            return None
        return None

    def gens_from(self, v):
        """generators starting at vertex v = (i,k): arrow, and connecting maps from (t,k) for maximal (s,t)"""
        i, k = v; out = []
        if i < self.n: out.append(('p', i, i + 1, k))
        if PLANT != 'noDA':
            for (s, t) in self.maxp:
                if t == i and not (PLANT == 'dropgen' and (s, t) == self.maxp[len(self.maxp) // 2]): out.append(('d', s, t, k))
        return out

    def proj_basis(self, x):
        i, k = x
        B = [('p', i, v, k) for v in range(i, self.U[i] + 1)]
        if PLANT != 'noDA': B += [('d', s, i, k) for s in range(self.L[i] + (PLANT == 'trunc'), i + 1)]
        return B

    def word(self, b):
        """generator word whose product is b (exact factorisation, coefficient 1)"""
        if b[0] == 'p':
            _, a, c, k = b; return [('p', v, v + 1, k) for v in range(a, c)]
        _, s, i, k = b; s0, t = self.maxp_of[s]
        return ([('p', v, v + 1, k) for v in range(i, t)] + [('d', s0, t, k)] +
                [('p', v, v + 1, k - 1) for v in range(s0, s)])

# ---------------- modules: dims {vertex: d}, mats {generator: matrix (d_end x d_start)} ----------------
class Mod:
    def __init__(self): self.dim = {}; self.mat = {}
    def total(self): return sum(self.dim.values())

def act(alg, M, g, vec):
    """vec (d x r) at start(g) -> its image at end(g) under g"""
    e = alg.end(g)
    if M.dim.get(e, 0) == 0 or vec.shape[0] == 0: return np.zeros((M.dim.get(e, 0), vec.shape[1]), dtype=np.int64)
    G = M.mat.get(g)
    if G is None: return np.zeros((M.dim[e], vec.shape[1]), dtype=np.int64)
    return mm(G, vec)

def apply_word(alg, M, w, vec):
    for g in w: vec = act(alg, M, g, vec)
    return vec

def omega(alg, M):
    """syzygy: kernel of a projective cover P -> M; returns (K, #summands). Asserts surjective + module map."""
    verts = [v for v, d in M.dim.items() if d]
    rad = {v: [] for v in verts}
    for v in verts:
        for g in alg.gens_from(v):
            e = alg.end(g)
            if M.dim.get(e, 0) and g in M.mat: rad[e].append(M.mat[g])
    tops = []  # (vertex, vector)
    for v in verts:
        R = np.hstack(rad[v]) if rad[v] else np.zeros((M.dim[v], 0), dtype=np.int64)
        for j in complement(R, M.dim[v]):
            t = np.zeros((M.dim[v], 1), dtype=np.int64); t[j, 0] = 1; tops.append((v, t))
    # basis of P at each vertex
    Pb = {}
    for idx, (x, _) in enumerate(tops):
        for b in alg.proj_basis(x): Pb.setdefault(alg.end(b), []).append((idx, b))
    pos = {y: {e: a for a, e in enumerate(L)} for y, L in Pb.items()}
    phi = {}
    for y, L in Pb.items():
        cols = [apply_word(alg, M, alg.word(b), tops[idx][1]) if M.dim.get(y, 0) else None for idx, b in L]
        phi[y] = np.hstack(cols) if M.dim.get(y, 0) else np.zeros((0, len(L)), dtype=np.int64)
    for v in verts: assert v in phi and len(rref(phi[v])[1]) == M.dim[v], "cover not surjective"
    # P's generator action and the module-map check
    GP = {}
    for y, L in Pb.items():
        for g in alg.gens_from(y):
            e = alg.end(g); tgt = Pb.get(e, [])
            G = np.zeros((len(tgt), len(L)), dtype=np.int64)
            for a, (idx, b) in enumerate(L):
                r = alg.mult(b, g)
                if r is not None:
                    G[pos[e][(idx, r[1])], a] = r[0] % PR
            GP[g] = G
            lhs = mm(phi[e], G) if tgt else np.zeros((M.dim.get(e, 0), len(L)), dtype=np.int64)
            rhs = act(alg, M, g, phi[y]) if M.dim.get(y, 0) else np.zeros((M.dim.get(e, 0), len(L)), dtype=np.int64)
            if lhs.shape == rhs.shape and lhs.size: assert not ((lhs - rhs) % PR).any(), f"not a module map at {g}"
    K = Mod(); Bk = {}
    for y, L in Pb.items():
        N = nullspace(phi[y], len(L)) if phi[y].shape[0] else np.eye(len(L), dtype=np.int64)
        if N.shape[1]: Bk[y] = N; K.dim[y] = N.shape[1]
    for g, G in GP.items():
        s, e = alg.start(g), alg.end(g)
        if s in Bk and e in Bk: K.mat[g] = solve(Bk[e], mm(G, Bk[s]))
        elif s in Bk: assert not mm(G, Bk[s]).any() if G.shape[0] else True
    return K, len(tops)

def interval(alg, a, b, k):
    M = Mod()
    for v in range(a, b + 1): M.dim[(v, k)] = 1
    for v in range(a, b): M.mat[('p', v, v + 1, k)] = np.ones((1, 1), dtype=np.int64)
    return M

def is_interval(M, a, b):
    """exact: M is the uniserial [a, b] in a single copy c; returns c or None"""
    vs = [v for v, d in M.dim.items() if d]
    if len(vs) != b - a + 1 or any(M.dim[v] != 1 for v in vs): return None
    ks = {k for _, k in vs}
    if len(ks) != 1: return None
    c = ks.pop()
    if sorted(i for i, _ in vs) != list(range(a, b + 1)): return None
    for v in range(a, b):
        G = M.mat.get(('p', v, v + 1, c))
        if G is None or G[0, 0] % PR == 0: return None
    return c

def first_return(alg, a, b, J, cap):
    M = interval(alg, a, b, 0); peak = 1
    for j in range(1, J + 1):
        M, _ = omega(alg, M); peak = max(peak, M.total())
        if M.total() == 0: return None, j, peak, 'zero'
        c = is_interval(M, a, b)
        want_up = PLANT == 'up'
        if c is not None and c != 0 and ((c > 0) if want_up else (c < 0)):
            cc = abs(c); return (cc, j - cc), j, peak, 'ret'
        if M.total() > cap: return None, j, peak, 'cap'
    return None, J, peak, 'J'

def builtin(alg):
    """Omega(P_i in copy 1) ~ I_i in copy 0 (copy -1 under --plant=up); all i"""
    bad = []
    for i in range(1, alg.n + 1):
        k = -1 if PLANT == 'up' else 1
        K, _ = omega(alg, interval(alg, i, alg.U[i], k))
        if is_interval(K, alg.L[i], i) != 0: bad.append(i)
    return bad

def objects(alg, spec):
    n, U = alg.n, alg.U; out = []
    for tok in spec.split(','):
        if tok == 'U': out += [('U%d-%d' % (a, b), a, b) for a in range(1, n + 1) for b in range(a, U[a] + 1)]
        elif tok == 'SP': out += [('S%d' % l, l, l) for l in range(1, n + 1)] + [('P%d' % l, l, U[l]) for l in range(1, n + 1)]
        elif tok[0] == 'S': l = int(tok[1:]); out.append((tok, l, l))
        elif tok[0] == 'P': l = int(tok[1:]); out.append((tok, l, U[l]))
        elif tok[0] == 'U': a, b = map(int, tok[1:].split('-')); out.append((tok, a, b))
    seen = set(); res = []
    for o in out:
        if (o[1], o[2]) not in seen: seen.add((o[1], o[2])); res.append(o)
    return res

def main():
    global PR, PLANT
    a = sys.argv[1:]; J, cap = 320, 4000
    for flag in ('--prime', '--J', '--cap'):
        if flag in a:
            i = a.index(flag); v = int(a[i + 1]); del a[i:i + 2]
            if flag == '--prime': PR = v
            elif flag == '--J': J = v
            else: cap = v
    for x in list(a):
        if x.startswith('--plant='): PLANT = x.split('=')[1]; a.remove(x)
    rel = a[0]; spec = a[1] if len(a) > 1 else 'U'
    alg = Alg(rel); t0 = time.time()
    bad = builtin(alg)
    print(f"{rel} n={alg.n} p={PR} plant={PLANT}: built-in nu P_i = I_i check: {'OK' if not bad else 'FAIL at ' + str(bad)}")
    slopes = {}; nret = 0; objs = objects(alg, spec)
    for name, x, y in objs:
        r, j, peak, why = first_return(alg, x, y, J, cap)
        if r is None:
            print(f"  {name:8s} no return ({why} at j={j}, peak dim {peak})"); continue
        c, d = r; sl = Fraction(d, c); slopes.setdefault(sl, []).append(name); nret += 1
        print(f"  {name:8s} Omega^{j} ~ shift {c} copies down: nu^{c} X ~ X[{d}]  slope {sl}  (peak dim {peak})")
    print(f"SUMMARY {rel} p={PR} plant={PLANT}: {nret}/{len(objs)} return; slopes " +
          "; ".join(f"{s} ({len(v)}: {' '.join(v[:6])}{' ...' if len(v) > 6 else ''})" for s, v in sorted(slopes.items())) +
          f"  [{time.time() - t0:.0f}s]")
    print("VERDICT:", "NOT FCY (two slopes)" if len(slopes) > 1 else "one slope: consistent with FCY" if slopes else "no returns")

if __name__ == '__main__':
    main()
