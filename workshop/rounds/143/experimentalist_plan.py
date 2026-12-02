"""T7/H-010 round 143: size the E-343 capped (8,4)(10,3) two-bystander cells at k = 4 before running them.
Usage: experimentalist_plan.py K CAPSECS "s,l:s,l;..." [--jobs J]
For each cell (same placement as rounds/127/experimentalist_gap2fix.py: min start 7, L = hi + margin + 7,
margin 1) it replays lnaMoves.localMutationSequences exactly to depth K-1, and at depth K counts the
admissible mutations it WOULD perform (mutationIsPossibleAtVertex only, no mutation).  Prints:
nodes expanded and mutations done to depth K-1, their seconds, mean seconds per mutation, the exact
number of depth-K mutations, and predicted seconds for the full K run = t(K-1) + calls_K * mean.
The depth-K LNAs are not computed, so this decides nothing about overlap; it only sizes the job.
Also: `check` mode runs the real search at K with this replay and compares with lm.localMutationSequences."""
import sys, signal, time
from multiprocessing import Pool
from quivermutation import lnaMoves as lm, overlap as ov, mutation, pathAlgebra, nakayama, lines

MARGIN = 1

def _alarm(*a): raise TimeoutError

def place(pat):
    lo = min(s for s, _ in pat); hi = max(s + k - 1 for s, k in pat)
    off = max(0, 7 - lo)
    pat = [(s + off, k) for s, k in pat]
    lo += off; hi += off
    L = hi + MARGIN + 7
    return L, lm.embedPattern(L, pat, 0), lo, hi

def replay(L, rl, lo, hi, K, countLast):
    """lnaMoves.localMutationSequences, instrumented.  countLast: at steps == 1 only count admissible moves."""
    allowed = list(range(max(1, lo - MARGIN), min(L, hi + 1 + MARGIN) + 1))
    startName = lines.className(rl)
    best, seen = {}, {}
    st = {"expanded": 0, "mut": 0, "mutsecs": 0.0, "last": 0, "keys": set()}
    def walk(A, steps, history):
        if steps == 0:
            return
        st["expanded"] += 1; st["keys"].add(lm._stateKey(A))
        dual = lm._quiet(pathAlgebra.dualPathAlgebra, A)
        for vertex in allowed:
            for signed in (vertex, -vertex):
                target = A if signed > 0 else dual
                if not lm._quiet(mutation.mutationIsPossibleAtVertex, target, vertex):
                    continue
                if countLast and steps == 1:
                    st["last"] += 1
                    continue
                t0 = time.time()
                nxt = lm._quiet(mutation.quiverMutationAtVertices, lm._copy(A), [signed])
                st["mutsecs"] += time.time() - t0; st["mut"] += 1
                if nxt is None:
                    continue
                key = lm._stateKey(nxt)
                seq = history + [signed]
                r = lm.asRelLengths(nxt, L)
                if r is not None:
                    name = lines.className(r)
                    if name != startName and (name not in best or len(seq) < len(best[name])):
                        best[name] = seq
                if seen.get(key, -1) >= steps - 1:
                    continue
                seen[key] = steps - 1
                walk(nxt, steps - 1, seq)
    walk(nakayama.LinearNakayamaAlgebra(L, rl), K, [])
    return best, st

def plan(a):
    pat, K, cap = a
    signal.signal(signal.SIGALRM, _alarm); signal.alarm(cap)
    t0 = time.time()
    try:
        L, rl, lo, hi = place(list(pat))
        best, st = replay(L, rl, lo, hi, K, True)
        secs = time.time() - t0
        mean = st["mutsecs"] / max(1, st["mut"])
        return (pat, "L", L, "K", K, "expanded<K", st["expanded"], "mut<K", st["mut"], "secs<K", round(secs, 1),
                "s/mut", round(mean, 4), "mut@K", st["last"], "distinct_expanded", len(st["keys"]), "pred_secs", round(secs + st["last"] * mean),
                "LNAs<K", len(best), "min_ov<K", min((ov.maxOverlap([int(c) for c in n]) for n in best), default=None),
                "base", ov.maxOverlap(rl))
    except TimeoutError:
        return (pat, "CAP", cap, "s (plan itself capped)")
    finally:
        signal.alarm(0)

def check(a):
    pat, K, cap = a
    L, rl, lo, hi = place(list(pat))
    mine, st = replay(L, rl, lo, hi, K, False)
    lib = lm.localMutationSequences(L, rl, lo, hi, K, MARGIN)
    return (pat, "K", K, "replay == library:", mine == lib, len(mine), "mut", st["mut"], "expanded", st["expanded"])

if __name__ == "__main__":
    mode = sys.argv[1] if sys.argv[1] in ("plan", "check") else "plan"
    args = sys.argv[2:] if sys.argv[1] in ("plan", "check") else sys.argv[1:]
    K, cap = int(args[0]), int(args[1])
    jobs = int(args[args.index("--jobs") + 1]) if "--jobs" in args else 4
    cells = [tuple(tuple(map(int, r.split(","))) for r in c.split(":")) for c in args[2].split(";")]
    print(mode, "K", K, "margin", MARGIN, "cap", cap, flush=True)
    with Pool(jobs) as p:
        for r in p.imap_unordered(check if mode == "check" else plan, [(c, K, cap) for c in cells]):
            print(*r, flush=True)
