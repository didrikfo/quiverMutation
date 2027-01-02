"""Round 171 skeptic (after review): non-naturality certified by dim Hom(T, id) = dim HH^q(A, nu^-p) = 1, without using the obstruction o.

If that dimension is 1, the natural families at each place i lie on one line L_i of Hom(T P_i, P_i), and rescaling the maps T(a_i) keeps L_i.  So among
draws whose f_i are pairwise non-proportional at one place i at most ONE is natural for some rescaling.  Printed per row and kind of family (20 draws each):
how many draws pass SQ, OB, RET; and 'non-natural >=' = draws - min over i of the largest set of draws that can share one line at i (f_i = 0 fits every line).
dim HH is computed by 162/experimentalist_twhh.py (Bardzell resolution, tensor powers; shares no code with the engine) at the same prime.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/skeptic_hh.py REL p1,q1 p2,q2 DRAWS ROW [PRIME]     ROW 0: T from p1,q1;  1: T from p2,q2"""
import os, random, sys, time
rel, a, b, draws, row = sys.argv[1:6]; p = sys.argv[6] if len(sys.argv) > 6 else str(2 ** 31 - 1); os.environ["TWP"] = p; t0 = time.time()
sys.path[:0] = ["workshop/rounds/171", "workshop/rounds/162"]
import numpy as np, experimentalist_twhh as H, skeptic_family as F
E = F.engine(rel, (a, b), ["--prime", p]); P = E["P"]; rk = E["NU"]["rank"]; assert P == H.P == int(p)
pq, rs = E["pairs"] if row == "0" else E["pairs"][::-1]; rng = random.Random(1711)
hh = dict(H.dims(H.alg(rel), pq[0] + 1)[-pq[0]]).get(pq[1], 0)
high = E["natural"](*pq)[0][0]; o = F.ETA["out"]; h, off, N = o["h"], o["off"], o["N"]
print("%s F_%d T = nu^%d[-%d] -> id, RET with (%d,%d): dim HH^%d(nu^-%d) = %d; (V3) fails at %d; dim SQ %d, dim {o = 0} %d" % (rel, P, *pq, *rs, pq[1], pq[0], hh, high, o["SQ"].shape[1], o["OB"].shape[1]))
print("  rank of the projection to place i (dim Hom >= 2 only), SQ / {o = 0}: " + ", ".join("i=%d: %d / %d of %d" % (i, rk(o["SQ"][off[i]:off[i] + h[i]]), rk(o["OB"][off[i]:off[i] + h[i]]), h[i]) for i in h if h[i] > 1))
def comb(K): return [int(v) for v in E["NU"]["mulmod"](K, np.array([[rng.randrange(P)] for _ in range(K.shape[1])], dtype=np.int64))[:, 0]]
def share(V):
    """largest number of the vectors V on one line"""
    nz = [v for v in V if any(v)]; zero = len(V) - len(nz)
    return zero + max([sum(rk(np.array([u, v], dtype=np.int64)) == 1 for v in nz) for u in nz] or [0])
for tag, mk in (("o = 0", lambda: comb(o["OB"])), ("SQ only", lambda: comb(o["SQ"])), ("free", lambda: [rng.randrange(1, P) for _ in range(N)])):
    Z, c, allthree = [], [0, 0, 0], 0
    for _ in range(int(draws)):
        z = mk(); sq, ob, no, _C = F.judge(E, pq, rs, z); Z.append(z); c[0] += sq; c[1] += ob; c[2] += not no; allthree += sq and ob and not no
    s = {i: share([z[off[i]:off[i] + h[i]] for z in Z]) for i in h if h[i]}; i = min(s, key=s.get)
    print("  %-8s %s draws: SQ yes %d, OB yes %d, RET yes %d, all three yes %d; non-natural >= %s (place %d)  (%.0f s)" % (tag, draws, *c, allthree, len(Z) - s[i] if hh == 1 else "?", i, time.time() - t0), flush=True)
