"""Round 166 skeptic: plants against Theorem T's finite check (round 165, theorist_twist.py) at its four algebras.
The code under test is theorist_twist.py's own (uni, homs, dsum) on theorist_sk.py (nu, cone, isiso); only the plants and the reasons are mine.
check(E, X, k, q):  V = cone(sum_j E_j (x) Hom^*(E_j, X) -> X);  is nu^k V ~ X[q] ?   Theorem T: X = P_i, (k, q) = (p1, q1).
Every refusal is labelled: "terms" (summands differ in some degree), "iso" (terms agree up to a shift, no isomorphism found), "shift" (iso, other q).
Truth of the NOs, known without the check:
  zero, kill, htp, dup   Krull-Schmidt at X = P_i with a component killed: V = V' + E_j[..], X[q] indecomposable, so NO unless V' = 0.  Predicted YES
                         iff X is a shift of some E_j whose isomorphism E_j[..] -> X is kept (the killed map factors through it, a change of basis), and
                         at X with no component (zero is then the right map).  First run of "maps" had YES where I expected NO; this is the reason
  other (N_15 only)      twist along the cycle of the OTHER slope at (10,11): would make every S obey slopes {11/10, 10/9} (Theorem C part 3), but slope 9/8 occurs
  powers                 nu^k T P_i ~ P_i[*] with k != p1 iff nu^(k-p1) P_i ~ P_i[*] : read off the returns of P_i in my round-159 code (stable category)
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/166/skeptic_twist.py MODE [NAME ..] [--Q]
  MODE = maps | objects | powers | selfcheck"""
import os, random, sys
import numpy as np
A0 = sys.argv[1:]; QQ = "--Q" in A0; A0 = [a for a in A0 if a != "--Q"]
sys.path[:0] = ["workshop/rounds/163", "workshop/rounds/165", "workshop/rounds/159", "workshop/rounds/166"]
sys.argv = ["x"] + ["--Q"] * QQ; import theorist_sk as K
import skeptic_guard as G
src = open("workshop/rounds/165/theorist_twist.py").read().replace("M % K.p", "K.red(M)").replace("dtype=np.int64", "dtype=K.DT")
src = src[:src.index("def run(")]                              # definitions only: uni, cplx, homs, dsum
def engine(rel):
    sys.argv = ["x", ",".join(rel), "all", "1,1"]; ns = {}; exec(compile(src, "theorist_twist.py", "exec"), ns); return ns
rng = random.Random(166)

def compare(al, X, Y):
    """(verdict, q): is Y ~ X[q]"""
    if not Y[0]: return "terms", None
    q = min(X[0]) - min(Y[0]); Z = K.shift(Y, -q)
    if {k: sorted(t) for k, t in X[0].items()} != {k: sorted(t) for k, t in Z[0].items()}: return "terms", None
    return ("same", q) if any(K.isiso(al, Z, X, rng) for _ in range(3)) else ("iso", q)

def comps(ns, E, X):
    """[(j, m, chain map E_j[-m] -> X)], a basis of every Hom^*(E_j, X)"""
    return [(j, m, {t + m: M for t, M in f.items()}) for j, Ej in enumerate(E) for m, L in ns["homs"](Ej, X).items() for f in L]

def twist(ns, E, X, cs):
    al = ns["al"]; cs = [c for c in cs if c is not None]
    if not cs: return X
    parts = [K.shift(E[j], -m) for j, m, _ in cs]; D = ns["dsum"](parts)
    f = {t: np.hstack([g[t] if t in g else np.zeros((len(X[0].get(t, [])), len(Y[0].get(t, []))), dtype=K.DT) for (_, _, g), Y in zip(cs, parts)]) for t in D[0]}
    return K.cone(al, D, X, f)

def verdict(ns, E, X, cs, k, q):
    v, r = compare(ns["al"], X, K.pw(ns["al"], twist(ns, E, X, cs), k))
    return "YES" if v == "same" and r == q else ("shift" if v == "same" else v)

def zero(f): return {t: M * 0 for t, M in f.items()}
def nullhtp(al, X, Z):
    """a random null-homotopic chain map X -> Z, or None if every one is the zero matrix"""
    h = {t: np.array([[K.draw(rng) if al.ok[x, z] else 0 for x in X[0][t]] for z in Z[0].get(t - 1, [])], dtype=K.DT).reshape(len(Z[0].get(t - 1, [])), len(X[0][t])) for t in X[0]}
    f = {}
    for t in X[0]:
        M = np.zeros((len(Z[0].get(t, [])), len(X[0][t])), dtype=K.DT)
        if t - 1 in Z[0]: M = M + K.mat(Z, t - 1) @ h[t]
        if t + 1 in X[0]: M = M + h[t + 1] @ K.mat(X, t)
        M = K.red(M)
        for i, z in enumerate(Z[0].get(t, [])):
            for j, x in enumerate(X[0][t]):
                if not al.ok[x, z]: M[i, j] = 0
        f[t] = M
    return f if any(np.any(M) for M in f.values()) else None
def gauge(cs):
    """random invertible change of basis inside every Hom^m(E_j, X)"""
    out = []
    for key in sorted({c[:2] for c in cs}):
        L = [c[2] for c in cs if c[:2] == key]
        while True:
            B = np.array([[K.draw(rng) for _ in L] for _ in L], dtype=K.DT)
            if len(K.rref(B)[1]) == len(L): break
        out += [(*key, {t: K.red(sum(L[a][t] * B[a, b] for a in range(len(L)))) for t in L[0]}) for b in range(len(L))]
    return out

def orbit(ns, x, y, p): 
    E = [ns["uni"](x, y)]
    while len(E) < p: E.append(K.nu(ns["al"], E[-1]))
    return E
def cycleWrong(ns, E):
    p = len(E); return sum(sum(map(len, ns["homs"](E[i], E[j]).values())) != (j in (i, (i + 1) % p)) for i in range(p) for j in range(p))
def returning(ns, p, q):
    al = ns["al"]; out = []
    for x in range(1, al.n + 1):
        for y in range(x, al.n + 1):
            if al.ok[x, y]:
                E = ns["uni"](x, y)
                if compare(al, E, K.pw(al, E, p)) == ("same", q): out.append((x, y))
    return out
def tally(L): return " ".join("%s %d" % (k, L.count(k)) for k in ("YES", "terms", "iso", "shift") if k in L) or "-"

DATA = {"N_15(3)": (8, 9), "N_15(8)": (8, 9), "N_14(4)": (11, 13), "N_14(6)": (11, 13)}
def main(mode, names):
    for name in names or DATA:
        rel = G.string(name); G.guard(name, rel); ns = engine(rel); al = ns["al"]; p, q = DATA[name]; p1, q1 = p + 1, q + 1
        Es = returning(ns, p, q); P = {i: ({0: [i]}, {}) for i in range(1, al.n + 1)}
        print("==", name, rel, "Q" if QQ else "F_%d" % K.p, "uniserials returning at (%d,%d):" % (p, q), Es, flush=True)
        if mode == "powers":
            import skeptic_nu3 as N3
            x, y = Es[0]; E = orbit(ns, x, y, p); a3 = N3.Alg(rel); V = {i: twist(ns, E, P[i], comps(ns, E, P[i])) for i in P}
            ret = {}                                             # engine's P_i = interval [l(i), i] = P_{n+1-i} of the string's algebra (N_n(r) is its own opposite)
            for i in P: r = N3.first_return(a3, al.n + 1 - i, a3.U[al.n + 1 - i], 2 * (p + q) + 12, 4000)[0]; ret[i] = r
            print("   projectives returning (round-159 code):", {i: r for i, r in ret.items() if r}); bad = 0; seen = {}
            top = 2 * p1 + p
            for k in range(1, top + 1):
                for i in P:
                    V[i] = K.nu(al, V[i]); v, s = compare(al, P[i], V[i]); d = k - p1; r = ret[i]
                    want = q1 + d // r[0] * r[1] if r and d % r[0] == 0 else (q1 if d == 0 else None)
                    bad += (s if v == "same" else None) != want
                    if v == "same": seen.setdefault((k, s), []).append(i)
            print("   nu^k T P_i ~ P_i[s], k = 1..%d:" % top, {ks: len(v) for ks, v in seen.items()}, "| cells differing from the prediction: %d of %d" % (bad, top * al.n), flush=True); continue
        if mode == "objects":
            for x, y in Es[:1]:
                E = orbit(ns, x, y, p); cs = {i: comps(ns, E, P[i]) for i in P}
                need = [[i for i in P if any(c[0] == j for c in cs[i])] for j in range(p)]
                for j in range(p):                               # drop E_j / count E_j twice: must fail exactly at the P_i that see E_j
                    for lab, f in (("drop", lambda c: [d for d in c if d[0] != j]), ("dup", lambda c: c + [d for d in c if d[0] == j])):
                        r = {i: verdict(ns, E, P[i], f(cs[i]), p1, q1) for i in P}
                        print("   %-4s E_%d: %s; NO exactly at the %d P_i with Hom^*(E_j, P_i) != 0: %s" % (lab, j, tally(list(r.values())), len(need[j]), [i for i in P if r[i] != "YES"] == need[j]), flush=True)
                print("   check (i) on the first %d and on %d terms of the orbit: wrong Hom^* dims" % (p - 1, p + 1), cycleWrong(ns, E[:-1]), cycleWrong(ns, E + [K.nu(al, E[-1])]), flush=True)
            np_ = [(x, y) for x in range(1, al.n + 1) for y in range(x, al.n + 1) if al.ok[x, y] and (x, y) not in Es]; w = []; g = []
            for x, y in np_:
                E = orbit(ns, x, y, p); w.append(cycleWrong(ns, E)); g.append([verdict(ns, E, P[i], comps(ns, E, P[i]), p1, q1) for i in P].count("YES"))
            print("   other %d uniserials as E (orbit cut at %d): check (i) passes at %d, least number wrong %d; check (ii) best %d of %d, full at %d" % (len(np_), p, w.count(0), min(w), max(g), al.n, g.count(al.n)), flush=True)
            if name.startswith("N_15"):
                for x, y in returning(ns, 9, 10):
                    E = orbit(ns, x, y, 9); print("   other slope, E = [%d,%d] (9,10): check (i) wrong dims %d; (ii) at (10,11): %s; at (9,10): %s" % (x, y, cycleWrong(ns, E), tally([verdict(ns, E, P[i], comps(ns, E, P[i]), 10, 11) for i in P]), tally([verdict(ns, E, P[i], comps(ns, E, P[i]), 9, 10) for i in P])), flush=True)
            continue
        R = {}; dims = {}; ncomp = {}; pat = []; off = 0; cyc = {frozenset(frozenset((k, tuple(sorted(t))) for k, t in K.shift(Z, min(Z[0]))[0].items()) for Z in orbit(ns, *e, p)) for e in Es}                                     # maps, selfcheck
        for x, y in Es:
            E = orbit(ns, x, y, p)
            for lab, X, k, s in ([(i, P[i], p1, q1) for i in P] if mode == "maps" else [(j, E[j], 1, 1) for j in range(p)]):
                cs = comps(ns, E, X); add = lambda n, c: R.setdefault(n, []).append(verdict(ns, E, X, c, k, s))
                for key in {c[:2] for c in cs}: d = sum(c[:2] == key for c in cs); dims[d] = dims.get(d, 0) + 1
                ncomp[len(cs)] = ncomp.get(len(cs), 0) + 1
                iso = [compare(al, X, E[c[0]])[0] == "same" for c in cs]         # X is a shift of E_j: then the other components factor through this one
                for S in range(1, 2 ** len(cs)):
                    v = verdict(ns, E, X, [(j, m, zero(f)) if S >> a & 1 else (j, m, f) for a, (j, m, f) in enumerate(cs)], k, s)
                    pat.append(v); off += (v == "YES") != any(t and not S >> a & 1 for a, t in enumerate(iso))
                add("right", cs); add("gauge", gauge(cs))
                if mode == "maps" or len(cs) > 1: add("zero", [(j, m, zero(f)) for j, m, f in cs])
                for a, (j, m, f) in enumerate(cs):
                    add("kill", cs[:a] + [(j, m, zero(f))] + cs[a + 1:])
                    h = nullhtp(al, K.shift(E[j], -m), X)
                    if h: add("htp", cs[:a] + [(j, m, h)] + cs[a + 1:])
                    for b, c in enumerate(cs):
                        if b != a and c[:2] == (j, m): add("dup map", cs[:a] + [(j, m, c[2])] + cs[a + 1:]); break
        for n, L in R.items(): print("   %-8s %4d runs: %s" % (n, len(L), tally(L)))
        print("   every nonempty set of components set to 0: %d runs: %s; not as predicted: %d; components per X: count %s; distinct cycles among the E: %d" % (len(pat), tally(pat), off, dict(sorted(ncomp.items())), len(cyc)))
        print("   dims of the nonzero Hom^m(E_j, X): count", dims, flush=True)
if __name__ == "__main__": main(A0[0], A0[1:])
