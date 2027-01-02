"""H-010 round 171: the truth behind maverick_rule.py on n vertices: does an interior TILTING walk (J = 0 at every step, 1 and n never mutated and still
the ends) make the row almost separate?  Breadth first over rows; one link = at most K steps from row to row (round 163's `links`).
  maverick_walk.py N K no        roots = rows with max overlap >= 2 that the rule does NOT exclude (expected: all lower)
  maverick_walk.py N K yes [R]   roots = rows that it excludes, longest block >= R (expected: none lowers); the whole component inside K is listed
  maverick_walk.py row ROW K     one row
  maverick_walk.py replay ROW M "v,v../v,v.."   replays blocks of mutations (renumbering the line after each) with M free vertices added on each side
Output: root, max overlap, number of rows reached, first almost separate row, words of the links."""
import sys, time
from multiprocessing import Pool
sys.path.insert(0, "workshop/rounds/163"); sys.path.insert(0, "."); sys.path.insert(0, "workshop/rounds/171")
import maverick_link as ml, maverick_rule as mr
def ov(row):
    r = mr.rels(row); return max([0] + [r[i][1] - r[i + 1][0] for i in range(len(r) - 1)])
def one(a):
    row, K, tilt = a; seen = {row: []}; todo = [row]
    while todo:
        new = []
        for u in todo:
            for v, seq in ml.links(([int(c) for c in u], K, tilt))[1].items():
                if v in seen: continue
                seen[v] = seen[u] + [(seq, v)]
                if ov(v) <= 1: return row, len(seen), v, seen[v]
                new.append(v)
        todo = new
    return row, len(seen), None, min(ov(v) for v in seen)
def replay(row, M, words):
    lm, mu = ml.lm, ml.mutation; row = "0" * M + row + "0" * M; n = len(row) + 2; out = [row]; ok = 0
    for w in words.split("/"):
        A = ml.nakayama.LinearNakayamaAlgebra(n, [int(c) for c in row])
        for s in map(int, w.split(",")):
            s += M if s > 0 else -M; assert 1 < abs(s) < n
            B = A if s > 0 else lm._quiet(ml.pathAlgebra.dualPathAlgebra, A)
            assert lm._quiet(mu.mutationIsPossibleAtVertex, B, abs(s)) and ml.tilting(A, s), ("not tilting", s); ok += 1
            A = lm._quiet(mu.quiverMutationAtVertices, lm._copy(A), [s])
        o = list(ml.nx.topological_sort(A.quiver)); assert (o[0], o[-1]) == (1, n); row = ml.name(lm.asRelLengths(lm._copy(A), n)); out.append(row)
    print("margin", M, "n", n, " -> ".join(out), "max overlap", ov(row), "tilting steps", ok)
if __name__ == "__main__":
    if sys.argv[1] == "row": print(mr.verdict(mr.ruleBeta(mr.rels(sys.argv[2]))), one((sys.argv[2], int(sys.argv[3]), True))); sys.exit()
    if sys.argv[1] == "replay": replay(sys.argv[2], int(sys.argv[3]), sys.argv[4]); sys.exit()
    N, K, mode = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; t0 = time.time(); roots = []
    for row in mr.rows(N):
        r = max([len(b) for b in mr.blocks(mr.rels(row))], default=0)
        if r < 2: continue
        free = mr.verdict(mr.ruleBeta(mr.rels(row)))[1] is not None
        if mode == "no" and free or mode == "yes" and not free and r >= (int(sys.argv[4]) if len(sys.argv) > 4 else 2): roots.append(row)
    print(len(roots), "roots", flush=True); hit = 0
    with Pool(4) as p:
        for row, k, v, w in p.imap_unordered(one, [(r, K, True) for r in roots]):
            hit += v is not None
            print(row, "ov", ov(row), "rows", k, "->", v, " ".join(f"{s}{t}" for s, t in w) if v else f"lowest max overlap {w}", flush=True)
    print(f"n={N} K={K} {mode}: {hit} of {len(roots)} roots reach an almost separate row, {time.time() - t0:.0f} s")
