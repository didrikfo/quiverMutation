"""Round 171 theorist, answer to the referee: a wider sample counted UP TO nu.  Walk on exceptional objects: start from the uniserials; draw X, Y from the pool, j in -6..6;
if Hom^*(X, nu^j Y) = k and Hom^*(nu^j Y, X) = 0, the cone of the map is exceptional; add it if it is not nu^i Z[*] for a pool object Z, |i| <= 40 or through a chain of such steps (found by term lists, then
each such merge is TESTED by an isomorphism; "merge failures" = equal term lists without one).  The smallest member of the nu-window is kept.  Half of the draws of X are from the row-b orbits found so far.  Every new nu-orbit is then classified:
  row b: shape (a = delta_i + delta_{i+5}), o = dim Hom^1(T'X, T_2 X), C = a shift of E_{i+5}, return at (11,13);  two-way: return;  N: a = delta_m + delta_{m+1}, in V_2 or not, degree step
First the same merge test is run on a draw of the generator of theorist_rowb.py (250, seed 5, F_P; not the same objects as there, since the random stream is shared with the tests).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/theorist_orbits.py REL STEPS SEED MAXTERMS"""
import sys, io, contextlib, collections, random, time
rel, STEPS, SEED, CAP = sys.argv[1], *map(int, sys.argv[2:5]); W = 20; t0 = time.time()
sys.argv = ["x", rel, "12,14", "11,13", "6,7", "11", "0", "--seed", "5"]; sys.path.insert(0, "workshop/rounds/169")
with contextlib.redirect_stdout(io.StringIO()): import theorist_half as H
rng = random.Random(SEED); low = lambda X: H.shift(X, min(X.degs())); key = lambda X: str(H.terms(low(X))); size = lambda X: sum(len(v) for v in X.T.values())
tot = lambda X, Y: sum(H.homs(X, Y).values()); E = [H.mod((2, 2))]
for j in range(10): E.append(H.nupow(E[-1], 1))
class Orbits:
    def __init__(s): s.ix = collections.defaultdict(list); s.rep = {}; s.fail = 0; s.n = 0
    def add(s, X):
        """(orbit number, is it new)"""
        win = {0: low(X)}
        for e in (1, -1):
            Y = X
            for i in range(1, W + 1): Y = H.nupow(Y, e); win[e * i] = low(Y)
        ks = {i: key(Y) for i, Y in win.items()}
        hit = set()
        for i in ks:
            for o, Z in s.ix.get(ks[i], []):
                if o in hit: continue
                if H.iso(win[i], Z): hit.add(o)
                else: s.fail += 1
        o = min(hit) if hit else s.n; s.n += not hit
        for k in s.ix: s.ix[k] = [(o if q in hit else q, Z) for q, Z in s.ix[k]]
        for i in ks:
            if all(q != o for q, _ in s.ix[ks[i]]): s.ix[ks[i]].append((o, win[i]))
        s.rep[o] = min([s.rep.pop(q) for q in sorted(hit)] + [min(win.values(), key=size)], key=size); s.last = hit
        return o, not hit
def classify(X):
    a = [H.homs(X, e) for e in E]; d = [sum(x.values()) for x in a]; out = []
    if H.iso(low(H.T(X, H.T2)), low(X)): return ["in V_2"]
    if H.iso(low(H.T(X, H.T1)), low(X)): return ["in V_1"]
    I = [j for j in range(11) if d[j]]
    if sum(d) == 2 and len(I) == 2 and I[1] - I[0] in (1, 10):
        m, w = I if I[1] - I[0] == 1 else I[::-1]; out.append("N: outside V_2, degree step %d" % (min(a[w]) - min(a[m]) - 13 * (w < m)))
    S = H.T(X, H.TH); f = H.homs(S, X)
    if sum(f.values()) == 1:
        (q, _), = f.items(); S = H.shift(S, -q); C = H.cone(S, X, H.pick(S, X, H.rng)[0]); r = H.ret(C, [11])[0] == (11, 13)
        if H.homs(X, S): out.append("two-way, deg f = %d, return %s" % (q, r))
        else:
            i = [i for i in range(11) if d == [int(j in (i, (i + 5) % 11)) for j in range(11)]]
            out.append("row b, deg f = %d, shape %s, o = %d, C = E_{i+5}: %s, return %s" % (q, bool(i), H.homs(S, H.T(X, H.T2)).get(1, 0), bool(i) and H.iso(low(C), low(E[(i[0] + 5) % 11])), r))
    return out or ["other"]
O = Orbits(); cnt = collections.Counter(); H.NR = 250; H.rng.seed(5)
for kind, X in H.objects():
    if H.homs(X, X) != {0: 1}: continue
    S = H.T(X, H.TH)
    if H.homs(S, X) != {0: 1} or H.homs(X, S) or H.iso(H.T(X, H.T1), X) or H.iso(H.T(X, H.T2), X): continue
    o, _ = O.add(X); cnt[o] += 1 + sum(cnt.pop(q, 0) for q in O.last if q != o)
print("REL %s F_P: %d row-b rows of theorist_rowb.py (250, seed 5) = %d nu-orbits, rows per orbit %s, merge failures %d; smallest members:" % (rel, sum(cnt.values()), len(cnt), sorted(cnt.values()), O.fail))
for X in O.rep.values(): print("   ", {t: X.T[t] for t in X.degs()})
O = Orbits(); made = 0; big = 0
for a in range(1, H.n + 1):
    for b in range(a, H.alg.U[a] + 1):
        X = H.mod((a, b))
        if H.homs(X, X) == {0: 1}: O.add(X)
n0 = len(O.rep); rb = set(); tag = {}
def note():
    for o, X in O.rep.items():
        if o not in tag: tag[o] = classify(X)
    return [o for o in O.rep if any(t.startswith("row b") for t in tag[o])]
for _ in range(STEPS):
    if time.time() - t0 > 480: print("stopped by the clock at step", _); break
    L = list(O.rep); rb = note(); X = O.rep[rng.choice(rb if rb and rng.random() < .5 else L)]; Y = H.nupow(O.rep[rng.choice(L)], rng.randint(-6, 6))
    if rng.random() < .5: X, Y = Y, X
    h = H.homs(X, Y)
    if sum(h.values()) != 1 or H.homs(Y, X): continue
    (m, _u), = h.items(); Z = H.shift(Y, m); C = H.cone(X, Z, H.pick(X, Z, rng)[0]); made += 1
    if not C.degs(): continue
    if size(C) > CAP: big += 1; continue
    assert H.homs(C, C) == {0: 1}; O.add(C)
note(); c = collections.Counter(s for o in O.rep for s in tag[o])
print("walk: %d steps, seed %d, %d cones, %d over %d terms; nu-orbits: %d uniserial, %d in all, smallest members up to %d terms; merge failures %d (%.0f s)" % (STEPS, SEED, made, big, CAP, n0, len(O.rep), max(map(size, O.rep.values())), O.fail, time.time() - t0))
for k, v in sorted(c.items()): print("  ", k, ":", v)
for o in note(): print("   row-b orbit:", tag[o][-1].split(", ")[3], {t: O.rep[o].T[t] for t in O.rep[o].degs()})
