"""Round 146 theorist: K0 test of a mechanism for N_17(6)'s (18, 4) family (E-370): tau^9 X ~ sigma(X)[2] with sigma a
fixed-point-free involution on the family (so first return tau^18 ~ [4], slope 2/9, set index 18).

K0 consequence (necessary, not sufficient): Phi^9 [X] = [Y] with Y a uniserial of the same family, Y != X, and Y -> X back.
Also prints, for every returning uniserial, the least k with Phi^k [X] = +-[uniserial], and the k <= 18 with Phi^k[X] = +-[X].
Uniserial a-b (1-based, as in maverick_tau output) = interval dimension vector on vertices a..b.  Both Coxeter conventions
(Phi = -C^T C^-1 and its transpose-inverse form) are tried; the one under which the known (4, 1) orbit 1-4 -> 4-9 -> 9-14 -> 14-17
is a chain of uniserial classes is used.
usage (repo root): .venv/bin/python workshop/rounds/146/theorist_n176.py"""
import sys
import sympy as sp
sys.path.insert(0, "workshop/rounds/139")
import theorist_zcong as TZ

N = 17; C = TZ.cartan(N, tuple(int(c) for c in "666666666660000"))
F18 = ["2-2", "3-3", "6-6", "8-8", "10-10", "12-12", "15-15", "16-16", "5-7", "5-8", "10-13", "11-13", "2-3", "15-16"]
F4 = ["1-4", "4-9", "9-14", "14-17"]
ORB = {"A8": F18[:8], "B4": F18[8:12], "C2": F18[12:]}

def vec(lbl):
    a, b = map(int, lbl.split("-")); return sp.Matrix([1 if a <= i + 1 <= b else 0 for i in range(N)])

# all uniserials: intervals of length <= 6 (rad^6 = 0)
UNI = {f"{a}-{b}": vec(f"{a}-{b}") for a in range(1, N + 1) for b in range(a, min(N, a + 5) + 1)}
KEY = {tuple(v): k for k, v in UNI.items()}

def name(v):
    t = tuple(v)
    if t in KEY: return "+" + KEY[t]
    t = tuple(-x for x in v)
    if t in KEY: return "-" + KEY[t]
    return None

for label, Phi in (("-C^T C^-1", -C.T * C.inv()), ("-C C^-T", -C * C.T.inv())):
    chain = [name(Phi * vec(x)) for x in F4]
    print("convention", label, ": Phi on the (4,1) orbit:", dict(zip(F4, chain)))
    if not all(chain): continue
    P9 = Phi ** 9; P18 = P9 * P9; print("  Phi^18 on the 14:", sorted(set(name(P18 * vec(x)) == "+" + x for x in F18)), "(True = Phi^18 [X] = [X])")
    print("  Phi^9 on the 14 (X -> Phi^9 [X]):")
    for o, mem in ORB.items():
        print("   ", o, ", ".join(f"{x} -> {name(P9 * vec(x))}" for x in mem))
    print("  Phi^4 on the (4,1) family:", [name(Phi ** 4 * vec(x)) for x in F4])
    # least k with Phi^k [X] = +-[uniserial], per family member, and the full list of uniserial hits for k <= 18
    for x in F18[:1] + F18[8:9] + F18[12:13]:
        hits = [(k, name(Phi ** k * vec(x))) for k in range(1, 19) if name(Phi ** k * vec(x))]
        print("  ", x, "uniserial classes along Phi^k, k <= 18:", hits)
    break
