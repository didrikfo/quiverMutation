"""H-010 round 170: does a child of a J != 0 step go on to an LNA with both ends kept?  Breadth-first search by interior, gate-admitted,
TILTING steps (J = 0) from each child; so the whole walk row -> ... -> LNA has exactly one J != 0 step.
  maverick_land.py search N DEPTH "row:v,v,..;row:v,v,.."   the sequence ends with the J != 0 step
  maverick_land.py harness ROW K       the library's own lnaMoves.localMutationSequences at vertices 2..n-1 (gate only, no guard): rows of lower overlap
  maverick_land.py replay "row:v,v,..;..."                 each step: gate, tilting, D kept, chi kept, SNF(C + C^T); the row reached"""
import sys, time
from multiprocessing import Pool
sys.path.insert(0, "workshop/rounds/170"); import maverick_jstep as m
import networkx as nx, sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from quivermutation import lnaMoves as lm, mutation, pathAlgebra, nakayama
import maverick_link as ml
def start(r): return nakayama.LinearNakayamaAlgebra(len(r) + 2, [int(c) for c in r])
def ok(A, s):
    T = A if s > 0 else lm._quiet(pathAlgebra.dualPathAlgebra, A)
    return bool(lm._quiet(mutation.mutationIsPossibleAtVertex, T, abs(s))), bool(lm._quiet(mutation.isTiltingAtVertex, T, abs(s)))
def land(B, n):
    t = lm.asRelLengths(lm._copy(B), n)
    if t is None: return None
    o = list(nx.topological_sort(B.quiver)); return ml.name(t) if (o[0], o[-1]) == (1, n) else None
def search(a):
    r, seq, K = a; n = len(r) + 2; A = start(r)
    for s in seq: assert ok(A, s)[0]; A = m.step(A, s)
    F = [(A, [])]; seen = {lm._stateKey(A)}; found = {}
    for k in range(1, K + 1):
        G = []
        for A, h in F:
            for v in range(2, n):
                for s in (v, -v):
                    if ok(A, s) != (True, True): continue
                    B = m.step(A, s)
                    if B is None or lm._stateKey(B) in seen: continue
                    seen.add(lm._stateKey(B)); t = land(B, n)
                    if t is not None: found.setdefault(t, h + [s])
                    G.append((B, h + [s]))
        F = G
        if found: break
    return r, seq, k, len(seen), found
def snf(C):
    M = sp.Matrix(C); D = smith_normal_form(M + M.T, domain=sp.ZZ); return sorted((abs(int(D[i, i])) for i in range(D.rows)), key=lambda v: (v == 0, v))
if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "harness":
        r, K = sys.argv[2], int(sys.argv[3]); n = len(r) + 2; f = lm.localMutationSequences(n, [int(c) for c in r], 2, n - 2, K, 0); hit = []
        for t, seq in f.items():
            A = start(r)
            for s in seq: A = m.step(A, s)
            e = land(A, n)
            if e and max(1, ml.ov(e)) < ml.ov(r): hit.append((e, seq))
        print(r, "K", K, "rows reached", len(f), "| ends kept and overlap lowered", hit, round(time.time() - t0, 1)); sys.exit()
    items = sys.argv[-1].split(";"); par = lambda s: (s.split(":")[0], [int(v) for v in s.split(":")[1].split(",")])
    if sys.argv[1] == "search":
        with Pool(4) as p:
            for r, seq, k, N, f in p.imap(search, [(*par(s), int(sys.argv[3])) for s in items]):
                print(r, seq, "then J = 0 steps: depth", k, "states", N, "->", f or "NO LNA with ends kept", round(time.time() - t0, 1), flush=True)
    else:
        for s in items:
            r, seq = par(s); A = start(r); n = len(r) + 2; print(r)
            for s in seq:
                a = m.data(m.cart(A), 0, n - 1); g = ok(A, s); A = m.step(A, s); C = m.cart(A); b = m.data(C, 0, n - 1)
                print("  %3d" % s, "gate", g[0], "tilting", g[1], "| D", "kept" if a["D"] == b["D"] else "CHANGED", "| chi", "kept" if a["chi"] == b["chi"] else "CHANGED",
                      "| all chi_pq", "kept" if a["Q"] == b["Q"] else "CHANGED", "| SNF tail", [v for v in snf(C) if v != 1], "| LNA", land(A, n))
