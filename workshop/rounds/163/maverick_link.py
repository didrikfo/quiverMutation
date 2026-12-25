"""H-010 round 163: engine checks of the marked-ends invariant.  Rows are library names (n = length + 2, digits <= 9).
A mutation sequence is INTERIOR here if it never mutates vertex 1 or n and the reached line has 1 as source and n as sink.
  maverick_link.py soundness N K [--jobs J]   every row of n = N vertices, all sequences of length <= K at vertices 2..N-1:
        interior links must preserve the marked invariant (Q + signed moments); links that move an end off the end (counted
        separately) need not: they are the planted NO.  Then: are the components equal to the marked classes?
  maverick_link.py pairs N                    every isolated pair of overlap >= 2 on N vertices: rows of lower overlap with the
        same marked invariant (none = no interior sequence of any length inside this window lowers it)
  maverick_link.py cell "cell;cell" M         the same test for given cells (E-343 notation), window = span + M each side + marks
  maverick_link.py clean N                    every max-overlap-2 row on N vertices containing (s,4)(s+2,3), split by E-343's "clean":
        how many share Q with an almost separate row (Q only: a necessary condition)
  maverick_link.py replay ROW "v,v,../v,v,.."  replays blocks of mutations, renumbering the line after each block
  maverick_link.py route ROW TARGET K         a shortest interior sequence, each step tested by mutation.isTiltingAtVertex"""
import sys, time
from multiprocessing import Pool
import networkx as nx, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import maverick_marked as mm
from quivermutation import lnaMoves as lm, mutation, pathAlgebra, nakayama
name = lambda r: "".join(map(str, r))

def cartan(r):
    n = len(r) + 2; C = np.zeros((n, n), dtype=object); last = n - 1; C[n - 1, n - 1] = 1
    for i in range(n - 2, -1, -1):
        if i < n - 2 and r[i]: last = min(last, i + int(r[i]) - 1)
        for j in range(i, last + 1): C[i, j] = 1
    return C

def moments(r):
    """v_i^T E Phi^k v_j for i, j in {1, n}, k = 0..n, with E = C and E(u, v) = -E(v, Phi u), Phi = -E^{-T} E... any fixed
    isometry-equivariant Phi does; here Phi = -E^{-1} E^T."""
    E = cartan(r); n = len(E); I = np.zeros((n, n), dtype=object)
    for i in range(n - 1, -1, -1):
        for j in range(n): I[i, j] = (1 if i == j else 0) - sum(E[i, k] * I[k, j] for k in range(i + 1, n))
    Phi = -I.dot(E.T); M = E.copy(); out = []
    for k in range(n + 1):
        out += [int(M[0, 0]), int(M[0, n - 1]), int(M[n - 1, 0]), int(M[n - 1, n - 1])]; M = M.dot(Phi)
    return tuple(out)

def tilting(A, s):
    B = A if s > 0 else lm._quiet(pathAlgebra.dualPathAlgebra, A)
    return lm._quiet(mutation.isTiltingAtVertex, B, abs(s))

def links(a):
    r, K, needTilt = a; n = len(r) + 2; seen = {}; keep = {}; lose = {}; nt = [0]
    def walk(A, left, hist):
        if not left: return
        dual = lm._quiet(pathAlgebra.dualPathAlgebra, A)
        for v in range(2, n):
            for s in (v, -v):
                if not lm._quiet(mutation.mutationIsPossibleAtVertex, A if s > 0 else dual, v): continue
                if not lm._quiet(mutation.isTiltingAtVertex, A if s > 0 else dual, v):
                    nt[0] += 1
                    if needTilt: continue
                B = lm._quiet(mutation.quiverMutationAtVertices, lm._copy(A), [s])
                if B is None: continue
                seq = hist + [s]; t = lm.asRelLengths(lm._copy(B), n)
                if t is not None:   # labels, not positions: vertex j stands for the unmutated P_j
                    o = list(nx.topological_sort(B.quiver)); d = keep if (o[0], o[-1]) == (1, n) else lose
                    if name(t) not in d or len(seq) < len(d[name(t)]): d[name(t)] = seq
                key = lm._stateKey(B)
                if seen.get(key, -1) >= left - 1: continue
                seen[key] = left - 1; walk(B, left - 1, seq)
    walk(nakayama.LinearNakayamaAlgebra(n, list(r)), K, [])
    return name(r), keep, lose, nt[0]

ov = lambda s: mm.overlap([int(c) for c in s])
if __name__ == "__main__":
    t0 = time.time(); J = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4
    if sys.argv[1] == "pairs":
        n = int(sys.argv[2]); cache = {}; tot = cand = 0
        for gap in range(1, n):
            for l1 in range(3, n):
                for l2 in range(max(3, l1 - gap + 1), n):
                    o = l1 - gap
                    if o < 2 or 1 + gap + l2 > n: continue
                    if o not in cache: cache[o] = mm.rows(n, o - 1)
                    for off in range(0, n - gap - l2):
                        r = [0] * (n - 1); r[off] = l1; r[off + gap] = l2
                        _, fu = mm.matches(cache[o], r); m = moments(r[:-1])
                        hit = [name(cache[o][i][:-1]) for i in fu if moments(cache[o][i][:-1]) == m]
                        tot += 1; cand += bool(hit)
                        if hit: print(name(r[:-1]), "overlap", o, "Q-equal", len(fu), "marked-equal rows of lower overlap", len(hit),
                                      [(h, ov(h)) for h in hit[:4]], flush=True)
        print("n", n, "isolated pairs (all shapes, all offsets)", tot, "with a candidate", cand, "secs", round(time.time() - t0, 1))
    elif sys.argv[1] == "cell":
        for c in sys.argv[2].split(";"):
            pat = mm.parse(c); m = int(sys.argv[3]); lo = min(a for a, l in pat); hi = max(a + l for a, l in pat); n = hi - lo + 3 + 2 * m
            r = mm.place(pat, 2 + m - lo, n); o = mm.overlap(r); T = mm.rows(n, o - 1); _, fu = mm.matches(T, r); w = moments(r[:-1])
            hit = sorted((ov(name(T[i][:-1])), name(T[i][:-1])) for i in fu if moments(T[i][:-1]) == w)
            print(c, "n", n, name(r[:-1]), "overlap", o, "marked-equal rows of lower overlap", len(hit), hit[:5], round(time.time() - t0, 1), flush=True)
    elif sys.argv[1] == "clean":
        n = int(sys.argv[2]); T = mm.rows(n, 1, 3); keys = {tuple(q) for q in mm.Q(T)}; R = mm.rows(n, 2); cnt = {}
        for i0 in range(0, len(R), 40000):
            S = [r for r in R[i0:i0 + 40000] if any(r[i] == 4 and r[i + 2] == 3 for i in range(n - 3)) and mm.overlap(r) == 2]
            if not S: continue
            for r, q in zip(S, mm.Q(S)):
                # clean (E-343): some (s,4)(s+2,3) has no relation starting at s-1, s+1 or s+3
                cl = any(r[i] == 4 and r[i + 2] == 3 and not r[i + 1] and not r[i + 3] and not (i and r[i - 1]) for i in range(n - 4))
                run33 = any(r[i] == 3 and r[i + 1] == 3 for i in range(n - 2)); k = ("clean" if cl else "non-clean", "has (3,3)" if run33 else "no (3,3)")
                a = cnt.setdefault(k, [0, 0, []]); a[0] += 1
                if tuple(q) in keys: a[1] += 1; a[2] = a[2][:3] + [name(r[:-1])]
        for k, a in sorted(cnt.items()): print("n", n, *k, "cells", a[0], "marked-equal to an almost separate row", a[1], a[2][:4], round(time.time() - t0, 1), flush=True)
    elif sys.argv[1] == "replay":
        A = nakayama.LinearNakayamaAlgebra(len(sys.argv[2]) + 2, [int(c) for c in sys.argv[2]]); n = len(sys.argv[2]) + 2; print(sys.argv[2])
        for block in sys.argv[3].split("/"):       # vertices are positions in the line reached after the previous block
            seq = [int(v) for v in block.split(",")]; ok = []
            for v in seq:
                ok.append(bool(lm._quiet(mutation.mutationIsPossibleAtVertex, A if v > 0 else lm._quiet(pathAlgebra.dualPathAlgebra, A), abs(v))) and bool(tilting(A, v)))
                A = lm._quiet(mutation.quiverMutationAtVertices, lm._copy(A), [v])
            o = list(nx.topological_sort(A.quiver)); r = lm.asRelLengths(A, n)   # asRelLengths renumbers A in place
            print(seq, "gate and tilting:", all(ok), "->", r and name(r), "overlap", r and ov(name(r)), "ends kept:", (o[0], o[-1]) == (1, n))
    elif sys.argv[1] == "soundness":
        n, K = int(sys.argv[2]), int(sys.argv[3]); R = mm.rows(n); q = mm.Q(R)
        inv = {name(r[:-1]): (tuple(map(int, q[i])), moments(r[:-1])) for i, r in enumerate(R)}
        par = {s: s for s in inv}
        def find(s):
            while par[s] != s: s = par[s]
            return s
        good = badl = lo = loq = nt = 0; ex = []
        with Pool(J) as p:
            for s, keep, lose, k in p.imap_unordered(links, [(tuple(map(int, r[:-1])), K, True) for r in R]):
                nt += k
                for t, seq in keep.items():
                    if inv[t] == inv[s]: good += 1; par[find(s)] = find(t)
                    else: badl += 1; ex.append((s, t, seq))
                for t in lose:
                    if t not in keep: lo += 1; loq += inv[t] != inv[s]
        cls = {}; comp = {}
        for s in inv: cls.setdefault(inv[s], []).append(s); comp.setdefault(find(s), []).append(s)
        print("n", n, "K", K, "rows", len(inv), "interior links", good + badl, "violations", badl, ex[:3],
              "| end-moving links", lo, "of which invariant differs", loq, "| gate-admitted non-tilting steps skipped", nt)
        print("marked classes", len(cls), "components", len(comp), "| classes with several overlaps",
              sum(len({ov(s) for s in c}) > 1 for c in cls.values()), "| Q-only classes", len({v[0] for v in inv.values()}))
        spl = [sorted(c) for c in cls.values() if len({find(s) for s in c}) > 1]
        print("classes not joined at this K:", len(spl), spl[:4], "secs", round(time.time() - t0, 1))
    else:
        s, t, K = sys.argv[2], sys.argv[3], int(sys.argv[4])
        for k in range(1, K + 1):
            _, keep, _, nt = links((tuple(map(int, s)), k, True))
            if t in keep: print(s, "->", t, keep[t], "all steps tilting (isTiltingAtVertex), ends kept"); break
        else: print(s, "->", t, "none at K <=", K)
