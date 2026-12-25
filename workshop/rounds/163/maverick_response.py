"""Round 163, answers to the review of maverick.md.
  maverick_response.py slide LMAX      [-t,-t] on (2,l)(3,l), l = 3..LMAX: gate, tilting, slides by one, ends kept
  maverick_response.py chi LMAX        exact (Z[x]) a, b, c, d of the padded pairs and of type A; prints chi_{p,q} - chi_A
  maverick_response.py bc0 NMAX [2]    (2: 2-arrow relations kept; default: dropped) almost separate rows with a relation of length >= 3 and b = c = 0 (mod P, 3 points), n <= NMAX
  maverick_response.py pair2 NMAX      every isolated pair of overlap exactly 2, minimal span n <= NMAX: b = c = 0? chi = type A at some pad?
  maverick_response.py collapse LMAX   [-n,-n] on the pair (l,l) flush with the sink n = l + 2: what it becomes
  maverick_response.py jnz N K [cells] gate-only and tilting-only walks (interior vertices): steps with J != 0, invariant broken or not;
        all rows on N vertices, or the given cells (E-343 notation) with margin N"""
import sys, time
from multiprocessing import Pool
import numpy as np, sympy as sp
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import maverick_marked as mm, maverick_link as ml
from quivermutation import lnaMoves as lm, mutation, nakayama
import networkx as nx
from sympy.polys.matrices import DomainMatrix
x = sp.symbols("x"); t0 = time.time()

def chi(r):                                 # r: relation lengths of vertices 1..n-2
    C = sp.Matrix(ml.cartan(r).tolist())    # det C = 1, so det(xC^T + C) = charpoly of -C^{-T} C
    M = DomainMatrix.from_Matrix(-(C.T.inv() * C)).convert_to(sp.ZZ); return sp.Poly([int(v) for v in M.charpoly()], x).as_expr()
def abcd(r):
    f = {(p, q): chi([0] * p + list(r) + [0] * q) for p in (0, 1) for q in (0, 1)}
    B, G = [sp.cancel((f[k] - f[0, 0]) / (x - 1)) for k in ((1, 0), (0, 1))]
    d = sp.cancel((f[1, 1] - f[1, 0] - f[0, 1] + f[0, 0]) / (x - 1) ** 2)
    b, c = sp.cancel(B - d), sp.cancel(G - d); return sp.cancel(f[0, 0] - b - c - d), b, c, d

def walk(a):
    r, K = a; _, k0, _, nt = ml.links((r, K, False))
    k1 = ml.links((r, K, True))[1] if nt else k0      # no J != 0 step met: the two walks are the same
    return r, k0, k1, nt

if __name__ == "__main__":
    m = sys.argv[1]
    if m == "slide":
        for l in range(3, int(sys.argv[2]) + 1):
            n = l + 5; r = [0] * (n - 2); r[1] = r[2] = l; done = False
            for t in range(2, n):
                A = nakayama.LinearNakayamaAlgebra(n, list(r)); ok = True
                for _ in (0, 1):
                    D = lm._quiet(lm.pathAlgebra.dualPathAlgebra, A)
                    if not lm._quiet(mutation.mutationIsPossibleAtVertex, D, t): ok = False; break
                    ok = ok and bool(ml.tilting(A, -t)); A = lm._quiet(mutation.quiverMutationAtVertices, lm._copy(A), [-t])
                    if A is None: ok = False; break
                if not ok or A is None: continue
                o = list(nx.topological_sort(A.quiver)); s = lm.asRelLengths(A, n)
                if s and [i for i, v in enumerate(s) if v == l] in ([2, 3], [0, 1]) and sum(map(bool, s)) == 2:
                    done = True; print("l", l, ml.name(r), "->", ml.name(s), [-t, -t], "gate and tilting True, ends kept", (o[0], o[-1]) == (1, n))
            if not done: print("l", l, "NO SLIDE FOUND")
    elif m == "chi":
        for nm, r in [("(4,3) gap 2", [4, 0, 3]), ("(3,4) gap 1", [3, 4])] + [("(%d,%d) gap 1" % (l, l), [l, l]) for l in range(3, int(sys.argv[2]) + 1)]:
            n = max(i + 1 + l for i, l in enumerate(r) if l); r = r + [0] * (n - 2 - len(r))
            a, b, c, d = abcd(r); a0, b0, c0, d0 = abcd([0] * (n - 2))
            print(nm, "n", n, "| b, c =", b, c, "| type A b, c =", b0, c0, "| a - a_A =", sp.factor(a - a0), "| d - d_A =", sp.factor(d - d0),
                  "| (d-d_A)/(a-a_A) =", sp.cancel((d - d0) / (a - a0)), flush=True)
    elif m == "collapse":
        for l in range(3, int(sys.argv[2]) + 1):
            n = l + 2; A = nakayama.LinearNakayamaAlgebra(n, [l, l] + [0] * (n - 4)); ok = []
            for _ in (0, 1):
                ok.append(bool(lm._quiet(mutation.mutationIsPossibleAtVertex, lm._quiet(lm.pathAlgebra.dualPathAlgebra, A), n)) and bool(ml.tilting(A, -n)))
                A = lm._quiet(mutation.quiverMutationAtVertices, lm._copy(A), [-n])
            s = lm.asRelLengths(A, n); print("l", l, ml.name([l, l] + [0] * (n - 4)), [-n, -n], "gate and tilting", ok, "->", s and ml.name(s))
    elif m == "pair2":
        N = int(sys.argv[2]); tot = nz = same = 0
        for l1 in range(3, N):
            for l2 in range(3, N):
                n = l1 - 1 + l2                             # starts 1 and l1 - 1, sink at l1 - 1 + l2
                if n > N: continue
                r = [0] * (n - 1); r[0] = l1; r[l1 - 2] = l2; q = mm.Q([r, [0] * (n - 1)]); tot += 1
                f = lambda j, k: int(q[0, 4 * j + k]); P = mm.P
                nz += any(f(j, 1) != f(j, 2) or (f(j, 3) - f(j, 1) - X * (f(j, 1) - f(j, 0))) % P for j, X in enumerate(mm.XS))
                j, X = 0, mm.XS[0]                          # b = c = 0: chi_s = a + d X^s; compare with type A, s = p + q <= 200
                D = [(int(q[0, k]) - int(q[1, k])) % P for k in (0, 1)]
                d = (D[1] - D[0]) * pow(X - 1, P - 2, P); a = D[0] - d; same += any((a + d * pow(X, s, P)) % P == 0 for s in range(201))
        print("isolated overlap-2 pairs with span <=", N, ":", tot, "| b or c != 0:", nz, "| equal to type A mod P at some pad s <= 200:", same)
    elif m == "bc0":
        for n in range(4, int(sys.argv[2]) + 1):
            R = mm.rows(n, 1, int(sys.argv[3]) if len(sys.argv) > 3 else 3); R = R[(R > 2).any(axis=1)]; bad = np.ones(len(R), bool)
            for i in range(0, len(R), 20000):
                q = mm.Q(R[i:i + 20000])
                for j, X in enumerate(mm.XS):
                    f, g, h, e = [q[:, 4 * j + k] for k in range(4)]      # (0,0),(1,0),(0,1),(1,1)
                    # b = c = 0 iff g = h and e - g = x (g - f)
                    bad[i:i + 20000] &= (g == h) & ((e - g - X * ((g - f) % mm.P)) % mm.P == 0)
            print("n", n, "rows", len(R), "with b = c = 0:", int(bad.sum()), [mm.name(v) for v in R[bad][:5]], round(time.time() - t0, 1), flush=True)
    elif m == "jnz":
        N, K = int(sys.argv[2]), int(sys.argv[3]); R = []
        if len(sys.argv) > 4:
            for c in sys.argv[4].split(";"):
                pat = mm.parse(c); lo = min(s for s, l in pat); n = max(s + l for s, l in pat) - lo + 3 + 2 * N
                R.append(tuple(mm.place(pat, 2 + N - lo, n)[:-1]))
        else: R = [tuple(map(int, r[:-1])) for r in mm.rows(N)]
        inv = lambda r: (tuple(map(int, mm.Q([list(r) + [0]])[0])), ml.moments(r))
        base = {r: inv(r) for r in R}; memo = {}; tot = [0] * 5; roots = []
        def I(s):
            if s not in memo: memo[s] = inv(tuple(map(int, s)))
            return memo[s]
        with Pool(4) as p:
            for r, k0, k1, nt in p.imap_unordered(walk, [(r, K) for r in R]):
                tot[0] += nt; tot[1] += len(k0); tot[2] += sum(I(s) != base[r] for s in k0); tot[3] += len(k1); tot[4] += sum(I(s) != base[r] for s in k1)
                if nt: roots.append((ml.name(r), nt))
                if len(sys.argv) > 4: print(ml.name(r), "J != 0 steps", nt, "links", len(k0), "min overlap", min([mm.overlap(r)] + [ml.ov(s) for s in k0]), round(time.time() - t0, 1), flush=True)
        print("n/margin", N, "K", K, "rows", len(R), "| gate-admitted steps with J != 0:", tot[0], "from", sorted(roots), "| gate-only links", tot[1], "broken", tot[2],
              "| tilting-only links", tot[3], "broken", tot[4], "| secs", round(time.time() - t0, 1), flush=True)
