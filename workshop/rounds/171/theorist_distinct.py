"""Round 171 theorist, answer to the referee: how many DIFFERENT objects are behind the counts of theorist_rowb.py and theorist_shapes.py?
Two objects count as one if their term lists (minimal projective complexes, lowest degree moved to 0) agree; "up to nu" also merges X with nu^j X, |j| <= 24
(every condition tested is nu-stable).  Equal term lists do not prove isomorphism, so the true number of objects is at least the one printed.
  mode rowb:   the two draws of theorist_all.sh (250, seed 5, F_P; 60, seed 6, F_32003): "b" = one-way, "2" = two-way; o = dim Hom^1(T'X, T_2 X); ret = C returns at (11,13)
  mode shapes: the draw of theorist_shapes.py (800, seed 7, F_P): exceptional X with a = delta_m + delta_{m+1}, in V_2 (tested against the E_m) or outside
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/theorist_distinct.py REL rowb|shapes"""
import sys, io, contextlib, collections, subprocess, json
rel, mode = sys.argv[1:3]; W = 12
def load(prime, nr, seed):
    sys.argv = ["x", rel, "12,14", "11,13", "6,7", "11", "0", "--prime", str(prime), "--seed", str(seed)]; sys.path.insert(0, "workshop/rounds/169")
    with contextlib.redirect_stdout(io.StringIO()): import theorist_half as H
    H.NR = nr; H.rng.seed(seed); return H
def key(H, X): return str(H.terms(H.shift(X, min(X.degs()))))
def orbit(H, X):
    out = [key(H, X)]
    for s in (1, -1):
        Y = X
        for _ in range(W): Y = H.nupow(Y, s); out.append(key(H, Y))
    return out
def classes(rows):                                      # merge rows whose nu-windows meet
    cl = []
    for r in rows:
        s = set(r["orb"]); hit = [c for c in cl if c & s]; cl = [c for c in cl if not c & s] + [s.union(*hit)]
    return len(cl)
if len(sys.argv) > 3:                                   # one draw in its own process (the prime is fixed at import)
    H = load(*map(int, sys.argv[3:6])); tot = lambda X, Y: sum(H.homs(X, Y).values()); rows = []
    for kind, X in H.objects():
        if H.homs(X, X) != {0: 1}: continue
        S = H.T(X, H.TH)
        if H.homs(S, X) != {0: 1} or H.iso(H.T(X, H.T1), X) or H.iso(H.T(X, H.T2), X): continue
        C = H.cone(S, X, H.pick(S, X, H.rng)[0])
        rows.append(dict(row="2" if H.homs(X, S) else "b", uni=kind == "uniserial", o=H.homs(S, H.T(X, H.T2)).get(1, 0), ret=H.ret(C, [11])[0] == (11, 13), orb=orbit(H, X)))
    print(json.dumps(rows)); sys.exit()
if mode == "rowb":
    R = []
    for d in (["2147483647", "250", "5"], ["32003", "60", "6"]):
        R += json.loads(subprocess.run([sys.executable, __file__, rel, mode] + d, capture_output=True, text=True, check=True).stdout)
    for w in "b2":
        for name, sel in (("all", lambda r: 1), ("o = 0", lambda r: r["o"] == 0), ("o != 0", lambda r: r["o"]), ("return", lambda r: r["ret"]), ("no return", lambda r: not r["ret"])):
            q = [r for r in R if r["row"] == w and sel(r)]
            print("REL %s %-7s %-9s: %3d rows, %2d of them uniserial, %3d distinct, %3d up to nu" % (rel, "row b" if w == "b" else "two-way", name, len(q), sum(r["uni"] for r in q), len({r["orb"][0] for r in q}), classes(q)))
else:
    H = load(2147483647, 800, 7); E = [H.mod((2, 2))]; G = collections.defaultdict(list)
    for j in range(10): E.append(H.nupow(E[-1], 1))
    low = lambda X: H.shift(X, min(X.degs()))
    for kind, X in H.objects():
        if H.homs(X, X) != {0: 1}: continue
        I = [j for j, e in enumerate(E) for _ in range(sum(H.homs(X, e).values()))]
        if len(I) != 2 or (I[1] - I[0]) not in (1, 10): continue
        inv = H.iso(H.T(X, H.T2), X); m = [j for j, e in enumerate(E) if H.iso(low(X), low(e))]
        G[inv].append(dict(orb=orbit(H, X), m=m))
    for inv, q in G.items():
        print("REL %s a = delta_m + delta_{m+1}, %s: %d rows, %d distinct, %d up to nu; shift of some E_m: %d, values of m: %s" % (rel, "in V_2" if inv else "outside V_2", len(q), len({r["orb"][0] for r in q}), classes(q), sum(bool(r["m"]) for r in q), sorted({j for r in q for j in r["m"]})))
