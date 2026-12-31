"""Round 169 toolsmith: rounds/167/theorist_natural.py over Q in exact fractions, behind a string guard (H-033, hypothesis of Theorem N / E-419).

Engine.  The three sources (135/maverick_nu2.py, 163/theorist_cert.py, 167/theorist_natural.py) are read from the repository and only their FIELD is
changed: int64 -> Python objects (int, Fraction), "% P" dropped, Fermat inverse -> 1/Fraction, randrange(P) -> an integer in 1..10^6.  Every edit is
counted (an edit that does not match raises).  P becomes the string "Q", so arithmetic with a forgotten P raises; `int` is replaced by a version that
raises on a non-integer; every matrix entering rref is asserted to hold ints and Fractions only.  This is the same algorithm, not a second one.
Second code (mode second): the referee's nu, Hom, cone and iso test (163/theorist_sk.py --Q), and HH^q(A, nu^-p) from 162/experimentalist_twhh.py with
its field changed the same way.  Neither shares code with the engine.
Guard.  Algebras are given by NAME, "N_15(3)"; the string is built from the name (166/skeptic_guard.py) and P_i, I_i read off by the engine are compared
with the definition: P_i = [i, min(n, i+r-1)], I_i = [max(1, i-r+1), i].  A string given as NAME=STRING must match.

usage (repo root): timeout 10m .venv/bin/python workshop/rounds/169/toolsmith_natq.py MODE
  run NAME p1,q1 p2,q2 [--back] [--plant=zero|free]     the rows of theorist_natural.py over Q
  table        the eight LNAs of E-419 and the NO controls over Q, each row compared field by field with the F_P row in 167/theorist_natural.out
  second NAME p1,q1 p2,q2 [--back]     second code over Q: cones of a generic T P_i -> P_i, and dim HH^q1(A, nu^-p1), HH^q2(A, nu^-p2)
  units NAME p1,q1 p2,q2 [--back] [--draw=z]   primes dividing a pivot of the exact run (none = the same run is valid over every field)
  prime l NAME p1,q1 p2,q2 [--back]     the F_l script itself with the family coefficient 1 (not random) and 300 draws of the isomorphism, for small l
  selftest     guard, field and truncation plants"""
import contextlib, io, math, random, re, sys, time, types
from fractions import Fraction
import numpy as np
W = "workshop/rounds/"; sys.path[:0] = [W + "166", W + "163"]
import skeptic_guard as G
LOG = None                                             # list of pivots, when a run is being logged
DRAW = lambda rng: rng.randint(1, 10 ** 6)

def qinv(x):
    if LOG is not None: LOG.append(Fraction(x))
    return 1 / Fraction(x)
def strictint(x=0, *a):
    if isinstance(x, Fraction) and x.denominator != 1: raise ValueError("truncation of %s" % x)
    return int(x, *a)
def exact(M):
    assert M.dtype == object and all(type(x) in (int, bool, Fraction) for x in M.flat), "inexact entry"; return M
def qmul(A, B):
    A, B = np.asarray(A, dtype=object), np.asarray(B, dtype=object)
    return A @ B if A.shape[1] else np.zeros((A.shape[0], B.shape[1]), dtype=object)

def edit(src, table):
    for pat, new, count in table:
        src, k = re.subn(pat, new, src); assert k == count, ("edit does not match", pat, k, count)
    return src
def field(src, extra=()):
    src = edit(src, extra)
    return re.sub(r" % P\b", "", src.replace("np.int64", "object")).replace("rng.randrange(P)", "DRAW(rng)")
def ns(name): return {"__name__": name, "qinv": qinv, "exact": exact, "qmul": qmul, "int": strictint, "DRAW": lambda r: DRAW(r)}

def engine(argv, trunc=False, nonF=False):
    """namespace of theorist_natural over Q for its argv (trunc=True leaves the two int(...) of the F_P script in, nonF=True drops the n_F term of o: plants)"""
    nu = open(W + "135/maverick_nu2.py").read().split("\nif __name__ ==")[0]
    nu = field(nu, [(r"pow\(int\((M\[\w+, \w+\])\), P - 2, P\)", r"qinv(\1)", 2), (r"M = np\.array\(M, dtype=np\.int64\) % P", "M = exact(np.array(M, dtype=object))", 1),
                    (r'(?s)def mulmod\(A, B\):.*?(?=\ndef rank)', "mulmod = qmul\n", 1)])
    NU = ns("nu2q"); exec(compile(nu, "nu2 over Q", "exec"), NU); NU["P"] = "Q"
    ce = field(open(W + "163/theorist_cert.py").read(), [(r'(?m)^src = open.*\n', "", 1), (r'(?m)^NU = \{\}\n', "", 1), (r'(?m)^exec\(compile.*\n', "", 1),
                    (r"\(-1\) \*\* m\b", "(-1) ** (m % 2)", 1)])      # (-1) ** -1 is the FLOAT -1.0; harmless mod P (below 2^53), an inexact entry here
    Z = types.ModuleType("theorist_cert"); Z.__dict__.update(ns("theorist_cert"), NU=NU); exec(compile(ce, "cert over Q", "exec"), Z.__dict__)
    keep = [] if trunc else [(r"int\(c\) \* f\[t\]", "c * f[t]", 1), (r"\[int\(v\) for v in", "[v for v in", 1)]
    na = field(open(W + "167/theorist_natural.py").read(), keep + [(r"F_%d", "%s", 1)] + [(r"\(1, cp\(f\[y\], nF", "(0, cp(f[y], nF", 1)] * nonF)
    N = ns("natural"); N["NU"] = NU
    if trunc: N["int"] = int
    old = sys.argv, sys.modules.get("theorist_cert"); sys.argv = ["x"] + list(argv); sys.modules["theorist_cert"] = Z
    try: exec(compile(na.replace('__name__ == "__main__"', "MAIN"), "natural over Q", "exec"), dict_main(N))
    finally:
        sys.argv = old[0]; sys.modules.pop("theorist_cert")
        if old[1]: sys.modules["theorist_cert"] = old[1]
    return N
def dict_main(N): N.setdefault("MAIN", False); return N

def guard(name):
    """the string of NAME (or of NAME=STRING, compared character by character)"""
    name, _, given = name.partition("="); s = G.string(name); G.guard(name, given or s); return name, s
def definition(N, name):
    n, r = map(int, re.findall(r"\d+", name)); a = N["alg"]
    assert a.n == n and all(a.proj(i) == (i, min(n, i + r - 1)) and a.inj(i) == (max(1, i - r + 1), i) for i in range(1, n + 1)), "not the algebra " + name

def rows(name, pairs, opts=(), trunc=False):
    """the printed rows, produced by the script's own main block"""
    name, s = guard(name); N = engine([s, *pairs, *opts], trunc); definition(N, name); out = io.StringIO()
    main = field(open(W + "167/theorist_natural.py").read().split('if __name__ == "__main__":')[1], [(r"F_%d", "%s", 1)])
    with contextlib.redirect_stdout(out): exec(compile("if 1:" + main, "main over Q", "exec"), N)
    return out.getvalue().splitlines()

norm = lambda l: re.sub(r"\s*\(\d+ s\)$", "", re.sub(r" (F_\d+|Q) ", " K ", l))
E419 = [("N_15(3)", "9,10", "16,18"), ("N_15(8)", "9,10", "16,18"), ("N_14(4)", "12,14", "11,13"), ("N_14(6)", "12,14", "11,13"), ("N_14(5)", "12,14", "5,6"),
        ("N_14(7)", "7,8", "9,10"), ("N_16(7)", "12,14", "7,8", "--back"), ("N_17(6)", "8,10", "18,22")]
NO = [("N_15(3)", "9,10", "8,9"), ("N_15(8)", "9,10", "8,9"), ("N_15(8)", "9,10", "8,9", "--plant=zero"), ("N_15(8)", "9,10", "8,9", "--plant=free"),
      ("N_15(8)", "9,10", "8,9", "--back"), ("N_16(7)", "12,14", "7,8"), ("N_16(8)", "12,14", "7,8"), ("N_15(8)", "9,11", "8,9")]
def table():
    rec = {norm(l) for l in open(W + "167/theorist_natural.out") if l.startswith("REL") for l in [l.rstrip()]}; tot = diff = 0
    for title, L in (("E-419's eight LNAs", E419), ("controls", NO)):
        print("==", title)
        for name, a, b, *o in L:
            t = time.time()
            for l in rows(name, (a, b), o):
                if l.startswith("REL"): tot += 1; same = norm(l) in rec; diff += not same; l = l.replace("REL ", name + " ") + ("  [= F_P row]" if same else "  [DIFFERS from every F_P row]")
                print(l, flush=True)
    print("rows over Q: %d, different from the recorded F_P row: %d" % (tot, diff))

def second(name, a, b, *o):
    global LOG
    back = "--back" in o
    name, s = guard(name); n, r = map(int, re.findall(r"\d+", name)); old = sys.argv; sys.argv = ["x", "--Q"]
    import theorist_sk as K
    sys.argv = old; assert K.p is None; al = K.A(s); rng = random.Random(169); pq = [tuple(map(int, x.split(","))) for x in (a, b)]
    assert all(bool(al.ok[i, j]) == (i <= j < i + r) for i in range(1, n + 1) for j in range(1, n + 1)), "not the algebra " + name
    # theorist_sk works over A^op; N_n(r)^op = N_n(r) with i -> n + 1 - i, and only counts are compared
    for (p, q), (u, v) in (pq, pq[::-1]):
        good = 0
        for i in range(1, n + 1):
            X = ({0: [i]}, {}); T = K.shift(K.pw(al, X, p), -q); C = K.cone(al, X, T, K.hom(al, X, T, rng)) if back else K.cone(al, T, X, K.hom(al, T, X, rng))
            good += (not C[0]) or K.isiso(al, K.shift(K.pw(al, C, u), -v), C, rng)
        print("%s Q, second code: cone of a generic %s returns with (%d,%d) at %d of %d" % (name, ("P_i -> nu^%d P_i[-%d]" if back else "nu^%d P_i[-%d] -> P_i") % (p, q), u, v, good, n), flush=True)
    src = open(W + "162/experimentalist_twhh.py").read()
    src = re.sub(r" % P\b", "", edit(src, [(r"pow\((row\[k\]|d\[s\]\[t0\]), -1, P\)", r"qinv(\1)", 2)])); H = {"__name__": "twhhq", "qinv": qinv}
    exec(compile(src, "twhh over Q", "exec"), H); H["P"] = "Q"; LOG = []; h = H["dims"](H["alg"](s), max(p for p, _ in pq) + 1)
    for p, q in pq:
        e = 1 if back else -1; d = dict(h[e * p]); print("%s Q, bimodule code: HH^*(A, nu^%d) = %s; dim HH^%d = %d" % (name, e * p, d, -e * q, d.get(-e * q, 0)))
    print("   bimodule code: %d pivots, product of those not +-1: %d" % (len(LOG), odd(LOG))); LOG = None

def odd(L):
    """product of numerators and denominators of the logged pivots that are not 1 or -1"""
    return math.prod({x.numerator * x.denominator for x in L if abs(x) != 1}) if L else 1
def units(name, a, b, *o):
    global LOG, DRAW
    z = next((int(x[7:]) for x in o if x.startswith("--draw=")), 1); o = [x for x in o if not x.startswith("--draw=")]      # plant: family times z
    name, s = guard(name); LOG = []; N = engine([s, a, b, *o]); definition(N, name); pq = N["pairs"]; Z = N["Z"]; tot = 1
    for (p, q), (u, v) in (pq, pq[::-1]):
        DRAW = lambda r: z
        high, hs, dc, do, e1, C, nz = N["natural"](p, q); rest = []; ys = {}
        for i in C: ys[i] = Z.shift(Z.nupow(C[i], u), -v); assert Z.terms(ys[i]) == Z.terms(C[i])
        main = abs(odd(LOG)); npiv = len(LOG)
        DRAW = lambda r: r.choice((-1, 0, 1))
        for i in C:                                    # an isomorphism g over Z_(l) for every prime l: the bad parts of several g have gcd 1
            bad = 0; rng = random.Random(i)
            for _ in range(300):
                if not C[i].degs(): bad = 1
                if bad == 1: break
                LOG = []
                if not Z.cone(ys[i], C[i], Z.pick(ys[i], C[i], rng)[0]).degs(): bad = math.gcd(bad, abs(odd(LOG)))
            rest.append(bad)
        tot = tot * main * math.prod(rest); LOG = []
        print("%s T = nu^%d[-%d]: families with o = 0: dim %d; %d pivots, product of those not +-1: %s; isomorphisms T' K(P_i) ~ K(P_i), bad part by i: %s" % (name, p, q, do, npiv, main, rest), flush=True)
    print("  =>", "every pivot is a unit in Z: same dimensions and returns over every field" if tot == 1 else "undecided at the primes dividing %d" % tot); LOG = None

def prime(l, name, a, b, *o):
    name, s = guard(name); old = sys.argv; sys.modules.pop("theorist_cert", None); src = open(W + "167/theorist_natural.py").read()
    src = edit(src, [(r"z = \[int\(v\) for v in NU\[\"mulmod\"\]\(K, np\.array\(\[\[rng\.randrange\(P\)\]", 'z = [int(v) for v in NU["mulmod"](K, np.array([[1]', 1), (r"range\(3\)", "range(300)", 1)])
    N = {"__name__": "__main__"}; sys.argv = ["x", s, a, b, "--prime", l, *o]; exec(compile(src, "natural over F_l", "exec"), N); sys.argv = old; definition(N, name)

def selftest():
    for bad in ("N_15(3)=333333333333", "N_15(3)=3333333333333", "N_15(3)=3333333333230", "N_15(8)=3333333333330"): print("guard refuses", bad, G.refuses(guard, bad))
    A = engine([G.string("N_15(4)"), "9,10", "16,18"]); print("definition check refuses N_15(4) under the name N_15(3):", G.refuses(definition, A, "N_15(3)"))
    try: A["NU"]["rref"](np.array([[0.5]])); print("float entry: NOT caught")
    except AssertionError as e: print("float entry caught:", e)
    try: strictint(Fraction(1, 2)); print("truncation: NOT caught")
    except ValueError as e: print("strict int caught:", e)
    M = np.array([[2, 4], [1, 2]], dtype=object); print("rank of [[2,4],[1,2]]:", A["NU"]["rank"](M), " nullspace:", A["NU"]["nullspace"](M, 2).T.tolist())
    base = [norm(l) for l in rows("N_15(3)", ("9,10", "16,18"))]
    print("int(...) of the F_P script left in: rows unchanged:", [norm(l) for l in rows("N_15(3)", ("9,10", "16,18"), trunc=True)] == base)
    for nm, p, q in (("N_15(3)", 9, 10), ("N_15(8)", 16, 18), ("N_14(4)", 11, 13)): print("n_F term of the obstruction dropped, %s, nu^%d[-%d]: dim with o = 0:" % (nm, p, q), engine([G.string(nm), "9,10", "16,18"], nonF=True)["natural"](p, q)[3], "(dim HH = 1)")
    p = 2147483647; print("rank of [[P]] over Q (0 over F_P):", A["NU"]["rank"](np.array([[p]], dtype=object)))

if __name__ == "__main__":
    t0 = time.time(); a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    if a[0] == "run": print("\n".join(rows(a[1], a[2:4], a[4:])))
    else: {"table": table, "second": second, "units": units, "prime": prime, "selftest": selftest}[a[0]](*a[1:])
    print("(%.0f s)" % (time.time() - t0))
