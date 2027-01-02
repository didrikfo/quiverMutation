"""Round 171 skeptic: planted non-natural families against the Theorem-N check (E-419, E-422, E-423), and the string guard around it.

A family is f = (f_i: F P_i -> G P_i), {F, G} = {id, T}.  Three tests can refuse it:  SQ  the squares with the arrows;  OB  the obstruction o = 0;
RET  K(P_i) ~ T' K(P_i) for every i (T' the other pair).  SQ and OB are relative to the chosen maps T(a_i).  GAUGE: replacing T by T_s, s the automorphism
of A scaling arrow i, gives an isomorphic functor (s is inner, the quiver is a tree) and the same T P_i.  So (c_i f_i) with all c_i != 0 is natural for
T_s as soon as f is natural for T: such a plant is INERT.  A plant is GENUINE if no rescaling of the T(a_i) makes it pass SQ and OB
(sufficient for non-natural, not necessary: where (V3) fails, o = 0 does not imply natural; there skeptic_hh.py certifies against dim HH = 1).
Engine: 167/theorist_natural.py, read from the repository, with one hook before the family is drawn and one after the T(a_i) are chosen (edits counted).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/skeptic_family.py MODE
  plants NAME p1,q1 p2,q2 [--back] [--prime p]    the plants at a uniform LNA N_n(r), through the guard
  zeros NAME p1,q1 p2,q2 [--back]     second certificate (own Coxeter matrix, no nu code): the cone of the ZERO map at P_i cannot return
  big REL p1,q1 p2,q2 DRAWS           LNAs with dim Hom > 1: families with o = 0 (NOT all natural: (V3) fails there), SQ only, free, and sparse
  guard NAME p1,q1 p2,q2 [--back] [i:j]   1-digit misspellings number i to j - 1 (at N_16(7): 112): the unguarded check (40 s cap each), and the guard (4 processes)
  tally NAME p1,q1 p2,q2 [--back]     compares the two .out files; the definition check with the string guard off"""
import random, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
W = "workshop/rounds/"; sys.path[:0] = [W + "166", W + "163"]
import skeptic_guard as G
ETA = {"c": None, "z": None, "out": None}

def engine(rel, pairs, opts):
    src = open(W + "167/theorist_natural.py").read()
    for a, b in (('    def path(W, ar, x, y):', '    if ETA["c"]: fa, ga = rescale(fa, ga, back, ETA["c"])\n    def path(W, ar, x, y):'),
                 ('    K = NU["nullspace"](M, N); dc = K.shape[1]\n', '    K = NU["nullspace"](M, N); dc = K.shape[1]; K0 = K\n'),
                 ('    if plant == "free":', '    ETA["out"] = dict(SQ=K0, OB=K, off=dict(off), h={i: H[i].h for i in PR}, N=N)\n    if ETA["z"] is not None: z = ETA["z"]\n    elif plant == "free":')):
        assert src.count(a) == 1, a; src = src.replace(a, b)
    P = {"__name__": "nat", "ETA": ETA}
    def rescale(fa, ga, back, c):                # T(a_i) -> multiple, so that (c_i f_i) commutes when (f_i) does
        p = P["P"]; u = lambda x: pow(x, p - 2, p); m = lambda d, k: {t: (M.astype(object) * k % p).astype(np.int64) for t, M in d.items()}
        if back: return fa, {i: m(g, c[i] * u(c[i + 1]) % p) for i, g in ga.items()}
        return {i: m(f, c[i + 1] * u(c[i]) % p) for i, f in fa.items()}, ga
    P["rescale"] = rescale; sys.argv = ["x", rel, *pairs, *opts]; exec(compile(src, "theorist_natural+hooks", "exec"), P); return P

def guarded(arg, pairs, opts):
    """the wrapper: NAME or NAME=STRING -> engine; refuses a string that is not the one of NAME, then an algebra that is not N_n(r) by definition"""
    name, _, s = arg.partition("="); s = s or G.string(name); G.guard(name, s); E = engine(s, pairs, opts); define(E["alg"], name); return E
def define(a, name):
    n, r = map(int, re.findall(r"\d+", name))
    assert a.n == n and all(a.proj(i) == (i, min(n, i + r - 1)) and a.inj(i) == (max(1, i - r + 1), i) for i in range(1, n + 1)), "not the algebra " + name

def inspan(E, K, z):
    if not any(z): return True
    v = np.array(z, dtype=np.int64)[:, None]; r = E["NU"]["rank"]
    return bool(K.size) and r(np.concatenate([K, v], axis=1)) == r(K)
def judge(E, pq, rs, z=None, c=None):
    """(SQ, OB, list of i where RET says NO, cones); z None = a random natural family"""
    ETA.update(z=z, c=c); C = E["natural"](*pq)[5]; o = ETA["out"]; ETA.update(z=None, c=None)
    no = [i for i in C if not E["returns"](C[i], *rs)]
    return (inspan(E, o["SQ"], z), inspan(E, o["OB"], z), no, C) if z is not None else (True, o["OB"].shape[1] > 0, no, C)
yn = lambda b: "yes" if b else "NO"
def line(tag, sq, ob, no, n): print("  %-58s SQ %-3s  OB %-3s  RET %s" % (tag, yn(sq), yn(ob), "yes (%d/%d)" % (n, n) if not no else "NO at i = %s" % ",".join(map(str, no))), flush=True)

def plants(arg, a, b, *opts):
    E = guarded(arg, (a, b), opts); P, n = E["P"], E["n"]; rng = random.Random(171); nz = lambda: rng.randrange(1, P)
    for (pq, rs) in (E["pairs"], E["pairs"][::-1]):
        judge(E, pq, rs); o = ETA["out"]; h, off, N = o["h"], o["off"], o["N"]; S = [i for i in h if h[i]]; assert max(h.values()) == 1
        assert o["OB"].shape[1] == 1; z0 = [int(v) for v in o["OB"][:, 0]]; supp = [i for i in S if z0[off[i]]]
        # a component = the places tied together by SQ
        comp = []; R = E["NU"]["rref"](o["SQ"].T)[0]
        for row in R:
            s = [i for i in S if row[off[i]]]
            if s: comp.append(s)
        part = sorted(sum(comp, [])) == S
        print("%s F_%d %s T = nu^%d[-%d], RET with (%d,%d): Hom != 0 at %d places, natural family nonzero at %d; SQ-components %s%s" % (arg, P, "id->T" if E["back"] else "T->id", *pq, *rs, len(S), len(supp), comp, "" if part else " (NOT a partition)"))
        line("natural", *judge(E, pq, rs, z0)[:3], n)
        c = {i: nz() for i in range(1, n + 1)}; z = list(z0)
        for i in S: z[off[i]] = z0[off[i]] * c[i] % P
        line("free rescaling c_i f_i", *judge(E, pq, rs, z)[:3], n); line("   same family, T(a_i) rescaled (gauge)", *judge(E, pq, rs, z, c)[:3], n)
        if len(comp) > 1:
            c = {}; k = nz()
            for i in range(1, n + 1):
                j = next((x for x, s in enumerate(comp) if i in s), None); c[i] = c.get(i - 1, k) if j is None else c[comp[j][0]] if comp[j][0] in c else nz()
            z = list(z0)
            for i in S: z[off[i]] = z0[off[i]] * c[i] % P
            line("one scalar per SQ-component", *judge(E, pq, rs, z)[:3], n); line("   same family, T(a_i) rescaled (gauge)", *judge(E, pq, rs, z, c)[:3], n)
            hit = []
            for s in comp:
                z = [0 if any(off[i] == k for i in s) else v for k, v in enumerate(z0)]; q = judge(E, pq, rs, z); hit.append(q[0] and not q[1] and q[2] == s)
                if s is comp[len(comp) // 2]: line("GENUINE: f = 0 on the component %s" % s, *q[:3], n)
            print("  f = 0 on one component, each of the %d: SQ yes, OB NO, RET NO exactly on that component: %d of %d" % (len(comp), sum(hit), len(comp)))
        # RET is decided place by place: run the zero map once
        zno = judge(E, pq, rs, [0] * N)[2]; line("zero family", True, True, zno, n)
        print("  f_i = 0 refused at %d of the %d places with Hom != 0; so RET accepts %s of the %d supports" % (len(set(zno) & set(S)), len(S), "exactly 1" if set(zno) == set(S) else "more than 1 (or 0)", 2 ** len(S)))

def zeros(arg, a, b, *opts):
    """If P_i + (T P_i)[+-1] ~ T' of itself, T' permutes two indecomposable summands, so T'^2 P_i ~ P_i and Phi^{2r}[P_i] = [P_i]."""
    import sympy
    G.guard(arg, G.string(arg)); n, r = map(int, re.findall(r"\d+", arg)); Cm = sympy.Matrix(n, n, lambda i, j: int(0 <= int(j) - int(i) < r)); Ph = -Cm.T * Cm.inv(); Ph2 = -Cm * Cm.T.inv()
    for (p, q), (u, v) in ((x, y) for L in [[tuple(map(int, s.split(","))) for s in (a, b)]] for x, y in (L, L[::-1])):
        res = []
        for M in (Ph, Ph2): X = M ** (2 * u); res.append([i + 1 for i in range(n) if X * Cm[i, :].T != Cm[i, :].T])      # row i of Cm = dim vector of P_i; one of M, M^-1, both conventions
        print("%s zero map at (%d,%d), return at (%d,%d) excluded by K0 at i = %s%s" % (arg, p, q, u, v, res[0], "" if res[0] == res[1] else " | other convention " + str(res[1])))

def big(rel, a, b, draws, *opts):
    E = engine(rel, (a, b), opts); P, n = E["P"], E["n"]; rng = random.Random(171); t0 = time.time()
    for (pq, rs) in (E["pairs"], E["pairs"][::-1]):
        judge(E, pq, rs); o = ETA["out"]; h, off, N = o["h"], o["off"], o["N"]; d = (o["SQ"].shape[1], o["OB"].shape[1])
        print("%s (%d,%d): dim Hom %s, sum %d; SQ %d, OB %d; rescalings add at most %d, so natural for some T_s: dim <= %d of %d" % (rel, *pq, list(h.values()), N, *d, n - 1, min(N, d[1] + n - 1), N))
        def comb(K): return [int(v) for v in E["NU"]["mulmod"](K, np.array([[rng.randrange(P)] for _ in range(K.shape[1])], dtype=np.int64))[:, 0]]
        def sparse():
            z = []
            for i in h: k = rng.randrange(h[i]) if h[i] else 0; z += [int(x == k) for x in range(h[i])]
            return z
        for tag, mk in (("OB = 0", lambda: comb(o["OB"])), ("SQ only", lambda: comb(o["SQ"])), ("free", lambda: [rng.randrange(1, P) for _ in range(N)]), ("one basis vector per place", sparse)):
            cnt = {}; ok = 0; flag = [0, 0, 0]
            for _ in range(int(draws)):
                z = mk(); sq, ob, no, _C = judge(E, pq, rs, z); ok += not no; flag[0] += sq; flag[1] += ob
                flag[2] += any(not inspan(E, o["OB"][off[i]:off[i] + h[i]], z[off[i]:off[i] + h[i]]) for i in h if h[i])      # f_i outside pr_i(OB = 0): not natural for any T_s
                for i in no: cnt[i] = cnt.get(i, 0) + 1
            print("  %-28s %s draws: SQ yes %d, OB yes %d, certified genuine %d, RET yes %d; NO by place %s  (%.0f s)" % (tag, draws, *flag, ok, dict(sorted(cnt.items())), time.time() - t0), flush=True)

def guard(arg, a, b, *opts):
    sl = next((o for o in opts if ":" in o), "0:999"); opts = [o for o in opts if ":" not in o]; s = G.string(arg); nb = list(G.neigh(s, 1))[slice(*map(int, sl.split(":")))]; own = G.paths(s); py = sys.executable
    def run(e):
        r = subprocess.run(["timeout", "40", py, W + "167/theorist_natural.py", e, a, b, *opts], capture_output=True, text=True)
        rows = re.findall(r"returns \(\d+,\d+\) at (\d+) of (\d+)", r.stdout)
        return "HOLDS" if "Theorem N HOLDS" in r.stdout else "not established" if "not established" in r.stdout else "timeout" if r.returncode == 124 else "error", rows, r.stderr.strip().splitlines()[-1:] 
    with ThreadPoolExecutor(4) as ex: out = list(ex.map(run, [s] + nb))
    print(arg, s, "itself:", out[0][0], out[0][1]); tab = {}
    for e, (v, rows, err) in zip(nb, out[1:]):
        k = ("same algebra" if G.paths(e) == own else "other algebra", "digit leaves the quiver" if G.illegal(e) else "legal string", v); tab.setdefault(k, []).append(e)
        if v == "error": tab.setdefault(("error text", "", err[0][:70] if err else "?"), []).append(e)
    for k, L in sorted(tab.items()): print("  %-13s | %-23s | unguarded check: %-16s %3d   e.g. %s" % (*k, len(L), L[:3]))
    print("  guard refuses %d of %d" % (sum(G.refuses(guarded, arg + "=" + e, (a, b), opts) for e in nb), len(nb)))
    n, r = map(int, re.findall(r"\d+", arg))
    for nm in ("N_%d(%d)" % x for x in ((n, r - 1), (n, r + 1), (n - 1, r), (n + 1, r))):
        E = engine(G.string(nm), (a, b), opts); print("  string of %s refused: %s; with the string guard off, the definition check refuses it: %s" % (nm, G.refuses(G.guard, arg, G.string(nm)), G.refuses(define, E["alg"], arg)))

def tally(arg, a, b, *opts):
    """(1) the RET NO list of the zero family in skeptic_plants.out = the K0 list in skeptic_zeros.out; (2) the definition check alone, string guard off, on the 1-digit misspellings"""
    R, K, cur = {}, {}, None
    for l in open(W + "171/skeptic_plants.out"):
        m = re.match(r"(N_\S+) (F_\d+) .*?nu\^(\d+)\[", l); cur = m.groups() if m else cur
        if "zero family" in l: R[cur] = re.search(r"i = ([\d,]+)", l).group(1)
    for l in open(W + "171/skeptic_zeros.out"):
        m = re.match(r"(N_\S+) zero map at \((\d+),.*i = \[(.*?)\]", l)
        if m: K[m.group(1), m.group(2)] = m.group(3).replace(" ", ""); assert "other" not in l
    print("zero map, engine list = K0 list: %d of %d rows" % (sum(K[x, c] == v for (x, _, c), v in R.items()), len(R)))
    s = G.string(arg); own = G.paths(s); c = {}
    for e in G.neigh(s, 1): k = ("same algebra" if G.paths(e) == own else "other algebra", "refused" if G.refuses(define, engine(e, (a, b), opts)["alg"], arg) else "accepted"); c[k] = c.get(k, 0) + 1
    print("definition check alone:", c)

if __name__ == "__main__":
    t0 = time.time(); m, *x = sys.argv[1:] or sys.exit(__doc__); {"plants": plants, "zeros": zeros, "big": big, "guard": guard, "tally": tally}[m](*x); print("(%.0f s)" % (time.time() - t0))
