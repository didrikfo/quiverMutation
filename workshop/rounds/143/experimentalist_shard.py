"""T7/H-010 round 143: one E-343 capped cell at k = 4, split into shards by first mutation.
Usage:
  experimentalist_shard.py moves CELL                       # list the root's admissible first moves (index, signed vertex)
  experimentalist_shard.py run K CELL IDX[,IDX..] [--jobs J] # one JSON line per first move: the k-step sequences starting with it
  experimentalist_shard.py merge K CELL FILE [FILE..]       # union of the shard lines; refuses if any first move is missing
  experimentalist_shard.py check K CELL                     # merge of all shards in-process == lnaMoves.localMutationSequences (small K)
CELL is "s,l:s,l:..." placed as in rounds/127/experimentalist_gap2fix.py (min start 7, L = hi + 1 + 7, margin 1).
Within a shard the search is lnaMoves.localMutationSequences' depth-aware DFS from the child, K - 1 steps;
the depth-aware `seen` makes each shard complete for its first move, so the union over all first moves is the
set of LNAs reached by <= K single mutations (the shortest sequence per LNA may differ; the set does not)."""
import sys, json, time, hashlib
from multiprocessing import Pool
from quivermutation import lnaMoves as lm, overlap as ov, mutation, pathAlgebra, nakayama, lines

MARGIN = 1
MD5 = hashlib.md5(open(mutation.__file__, "rb").read()).hexdigest()[:10]

def parse(c): return tuple(tuple(map(int, r.split(","))) for r in c.split(":"))

def place(pat):
    lo = min(s for s, _ in pat); hi = max(s + k - 1 for s, k in pat)
    off = max(0, 7 - lo)
    pat = [(s + off, k) for s, k in pat]
    lo += off; hi += off
    L = hi + MARGIN + 7
    return L, lm.embedPattern(L, pat, 0), lo, hi

def allowedOf(L, lo, hi): return list(range(max(1, lo - MARGIN), min(L, hi + 1 + MARGIN) + 1))

def moves(A, allowed):
    dual = lm._quiet(pathAlgebra.dualPathAlgebra, A)
    out = []
    for v in allowed:
        for s in (v, -v):
            if lm._quiet(mutation.mutationIsPossibleAtVertex, A if s > 0 else dual, v):
                out.append(s)
    return out

def search(A, steps, history, allowed, L, startName, best):
    """lnaMoves.localMutationSequences' walk, from A with `steps` left (own seen dict)."""
    seen = {}
    def walk(A, steps, history):
        if steps == 0:
            return
        for s in moves(A, allowed):
            nxt = lm._quiet(mutation.quiverMutationAtVertices, lm._copy(A), [s])
            if nxt is None:
                continue
            key = lm._stateKey(nxt)
            seq = history + [s]
            r = lm.asRelLengths(nxt, L)
            if r is not None:
                name = lines.className(r)
                if name != startName and (name not in best or len(seq) < len(best[name])):
                    best[name] = seq
            if seen.get(key, -1) >= steps - 1:
                continue
            seen[key] = steps - 1
            walk(nxt, steps - 1, seq)
    walk(A, steps, history)

def shard(a):
    K, cell, idx = a
    t0 = time.time()
    L, rl, lo, hi = place(list(cell))
    allowed = allowedOf(L, lo, hi)
    root = nakayama.LinearNakayamaAlgebra(L, rl)
    first = moves(root, allowed)[idx]
    startName = lines.className(rl)
    best = {}
    child = lm._quiet(mutation.quiverMutationAtVertices, lm._copy(root), [first])
    if child is not None:
        r = lm.asRelLengths(child, L)
        if r is not None and lines.className(r) != startName:
            best[lines.className(r)] = [first]
        search(child, K - 1, [first], allowed, L, startName, best)
    return {"cell": cell, "K": K, "idx": idx, "first": first, "child_none": child is None,
            "reached": best, "secs": round(time.time() - t0, 1), "mutation_md5": MD5}

def summary(K, cell, best):
    L, rl, lo, hi = place(list(cell))
    base = ov.maxOverlap(rl)
    ovs = {n: ov.maxOverlap([int(c) for c in n]) for n in best}
    lowest = min(ovs, key=ovs.get) if ovs else None
    return {"cell": cell, "K": K, "L": L, "base": base, "reached": len(best),
            "min": ovs[lowest] if ovs else None, "lowered": sum(o < base for o in ovs.values()),
            "best": lowest, "seq": best.get(lowest)}

def union(lines_):
    best = {}
    for d in lines_:
        for n, seq in d["reached"].items():
            if n not in best or len(seq) < len(best[n]):
                best[n] = seq
    return best

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "moves":
        cell = parse(sys.argv[2]); L, rl, lo, hi = place(list(cell))
        ms = moves(nakayama.LinearNakayamaAlgebra(L, rl), allowedOf(L, lo, hi))
        print(json.dumps({"cell": cell, "L": L, "allowed": allowedOf(L, lo, hi), "moves": ms, "n": len(ms)}))
    elif mode == "run":
        K, cell = int(sys.argv[2]), parse(sys.argv[3])
        idxs = [int(x) for x in sys.argv[4].split(",")]
        jobs = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4
        with Pool(jobs) as p:
            for d in p.imap_unordered(shard, [(K, cell, i) for i in idxs]):
                print(json.dumps(d), flush=True)
    elif mode == "merge":
        K, cell = int(sys.argv[2]), parse(sys.argv[3])
        ds = []
        for f in sys.argv[4:]:
            for line in open(f):
                if line.startswith("{"):
                    d = json.loads(line)
                    if tuple(map(tuple, d["cell"])) == cell and d["K"] == K:
                        ds.append(d)
        L, rl, lo, hi = place(list(cell))
        n = len(moves(nakayama.LinearNakayamaAlgebra(L, rl), allowedOf(L, lo, hi)))
        got = sorted({d["idx"] for d in ds})
        if got != list(range(n)):
            print("INCOMPLETE: have", got, "of", n, "first moves -- no verdict"); sys.exit(1)
        out = summary(K, cell, union(ds))
        out["shards"] = n; out["cpu_secs"] = round(sum(d["secs"] for d in ds), 1)
        out["md5"] = sorted({d["mutation_md5"] for d in ds})
        print(json.dumps(out))
    elif mode == "check":
        K, cell = int(sys.argv[2]), parse(sys.argv[3])
        L, rl, lo, hi = place(list(cell))
        n = len(moves(nakayama.LinearNakayamaAlgebra(L, rl), allowedOf(L, lo, hi)))
        mine = union([shard((K, cell, i)) for i in range(n)])
        lib = lm.localMutationSequences(L, rl, lo, hi, K, MARGIN)
        print("shards", n, "union LNAs", len(mine), "library LNAs", len(lib), "same set:", set(mine) == set(lib))
