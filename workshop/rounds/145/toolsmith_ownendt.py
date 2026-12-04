"""Round 145 (toolsmith), T5 / H-023: child = End(T)^op on the 14 J = 0 steps of E-357 (n = 11), End(T) rebuilt on
E-357's `Own` ideal engine (workshop/rounds/139/toolsmith_homj0.py, imported unchanged) instead of `ap.idealBasis`.

What changes against round 143 (workshop/rounds/143/toolsmith_endt357.py, E-365):
  OwnCat  : the path category of the parent A = kQ/I with Hom(P_x, P_y) = (paths x ~> y) / e_x I e_y, where e_x I e_y is
            spanned by ALL p r q (Own.I, exact Fractions); normal form = full row reduction of those spanning vectors with
            longest-path pivots (own code below).  No call to `arrowPaths` maths (idealBasis, reduceAgainstPivots,
            allPathsBetween, arrowsOutOf): the out-arrows of k are read from the networkx quiver.
  OwnEndT : the round-134 `EndT` (chain maps mod homotopy, multiplication table, radical), unchanged except that its
            path category is OwnCat and T is built from the quiver directly.
  J       : from Own (`own_verdict`, E-357's own Hom(T, T[-1]) and approximation), not the library `perI` copy.
  child   : Cartan of the child's ideal on two own engines, `Own` (all p r q, rank) and round-131 `Alg`; End(T)'s Cartan
            must equal both.  The child itself (reducePathAlgebra(quiverMutationAtVertex(A, k))) is the object under test.
Round-145 revision (referee item 1): every End(T) table is checked for associativity (`assoc`, failing basis triples,
printed per row as nonassoc=); an ISO on a non-associative table becomes NO:assoc (also for PDROP / PERR plants).
Verdict: round-134 `iso` (label-preserving, Cartan, rad/rad^2, Groebner over QQ), both orientations, unchanged.
Also reported: ISO between the library-ideal End(T) (round 143) and the Own-ideal End(T) is implied when both say ISO to
the same child; the per-slot Cartan of the two End(T) tables and of the parent (Own vs library) are compared directly.
Power:
  KILL/IDENT/DROP plants of the child (round-143 family, same quiver and same Cartan), against the OWN End(T);
  SWAP  : child of step d against OWN End(T) of a neighbouring step;
  PDROP : planted error in the parent ideal: OWN End(T) of A with one relation generator dropped, against the true
          child (truth: a different algebra unless the dropped generator lies in the ideal of the others; checked by Own
          dims: a drop that keeps every Hom dimension of A is reported as 'redundant' and not counted);
  PERR  : planted error in the engine itself: OwnCat with the last ideal spanning vector of one slot deleted (a silent
          engine bug); must change the verdict or be caught by the Cartan cross-check.
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/145/toolsmith_ownendt.py [a|b|all] [tmax]
  timeout 10m .venv/bin/python -W ignore workshop/rounds/145/toolsmith_ownendt.py lna CLASSNAME [tmax]   # every gate-admitted
           J = 0 vertex of one LNA parent (acyclic monomial)
"""
import sys, time, collections, types, warnings
from fractions import Fraction
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/129'); sys.path.insert(0, 'workshop/rounds/131')
sys.path.insert(0, 'workshop/rounds/134'); sys.path.insert(0, 'workshop/rounds/139'); sys.path.insert(0, 'workshop/rounds/143')
warnings.simplefilter('ignore')
import networkx as nx
import theorist_endt as E
import theorist_jsilt as J
import toolsmith_homj0 as H          # Own, own_verdict (E-357)
import toolsmith_endt357 as R143     # steps, profile_alg, profile_E, plants (round 143)
from quivermutation import nakayama as nk, mutation, procedure, arrowPaths as ap   # ap: only projectPath, for the stand-in's vertex sequences

# ---------------------------------------------------------------- own path category
class OwnCat:
    def __init__(s, A, perr=None):
        s.O = H.Own(A); s._p = {}; s._b = {}; s.perr = perr
    def _red(s, x, y):
        if (x, y) in s._p: return s._p[(x, y)]
        rk = {p: i for i, p in enumerate(sorted(s.O.P[(x, y)], key=lambda p: (-len(p), repr(p))))}
        vecs = list(s.O.I[(x, y)])
        if s.perr == (x, y) and vecs: vecs = vecs[:-1]
        piv = {}
        for v in vecs:
            row = s._reduce({p: Fraction(c) for p, c in v.items() if c}, piv)
            if not row: continue
            h = min(row, key=rk.__getitem__); f = row[h]; row = {p: c / f for p, c in row.items()}
            for h2, r2 in piv.items():
                if h in r2:
                    g = r2[h]; piv[h2] = {p: r2.get(p, 0) - g * row.get(p, 0) for p in set(r2) | set(row)}
                    piv[h2] = {p: c for p, c in piv[h2].items() if c}
            piv[h] = row
        s._p[(x, y)] = piv
        s._b[(x, y)] = [p for p in sorted(s.O.P[(x, y)], key=lambda p: (len(p), repr(p))) if p not in piv]
        return piv
    @staticmethod
    def _reduce(row, piv):
        row = dict(row)
        for h, r in piv.items():
            if h in row:
                f = row[h]; row = {p: row.get(p, 0) - f * r.get(p, 0) for p in set(row) | set(r)}
                row = {p: c for p, c in row.items() if c}
        return row
    def basis(s, x, y):
        if x == y: return [()]
        s._red(x, y); return s._b[(x, y)]
    def nf(s, comb, x, y):
        if x == y: return {(): Fraction(comb.get((), 0))} if comb.get((), 0) else {}
        out = s._reduce({p: Fraction(c) for p, c in comb.items() if c}, s._red(x, y))
        assert all(p in s._b[(x, y)] for p in out), 'normal form left a pivot'
        return out
    def mul(s, f, g, x, y, z):
        out = collections.Counter()
        for p, a in f.items():
            for q, b in g.items(): out[p + q] += a * b
        return s.nf({k: v for k, v in out.items() if v}, x, z)

def T_plus_own(A, k):
    outs = sorted(A.quiver.out_edges(k, keys=True))
    Y = ({-1: [k], 0: [b[1] for b in outs]}, {-1: {(0, j): {(b,): 1} for j, b in enumerate(outs)}})
    return [('Y', Y)] + [(i, ({0: [i]}, {})) for i in sorted(A.quiver.nodes) if i != k]

class OwnEndT(E.EndT):
    def __init__(s, A, k, perr=None):
        s.C = OwnCat(A, perr); s.k = k
        s.T = T_plus_own(A, k)
        s.lab = [k if nm == 'Y' else nm for nm, _ in s.T]
        s.idx = {l: n for n, l in enumerate(s.lab)}
        s.V = {}; s.basis = {}; s.B = {}
        for X in range(len(s.T)):
            for Yy in range(len(s.T)): s._hom(X, Yy)

def ns(A, rels):   # algebra stand-in for Own: quiver + arrow relations (+ matching vertex sequences, as round-129 deser)
    return types.SimpleNamespace(quiver=A.quiver, arrowRels=rels, rels=[[list(ap.projectPath(p)) for p in r] for r in rels])

def own_cartan(A):
    O = H.Own(A); return {(x, y): (1 if x == y else O.dim(x, y)) for x in O.V for y in O.V}

import contextlib
@contextlib.contextmanager
def nolib():
    """while building the own End(T) and running iso: the library ideal maths raises if called (proof of non-use)."""
    names = ('idealBasis', 'reduceAgainstPivots', 'allPathsBetween', 'arrowsOutOf'); old = {n: getattr(ap, n) for n in names}
    def boom(*a, **k): raise RuntimeError('library ideal code called inside the own engine')
    for n in names: setattr(ap, n, boom)
    try: yield
    finally:
        for n, f in old.items(): setattr(ap, n, f)

import itertools
def assoc(Et):
    """number of basis triples (a, b, c) with (ab)c != a(bc) in the End(T) table Et.M ("f then g": M[(X,Y,Z)][a][b] = a.b
    in Hom(T_X, T_Z)); copied from the skeptic's round-145 skeptic_coef.py.  iso() never checks this."""
    n = len(Et.T); M = Et.M; bad = 0
    for X, Y, Z, W in itertools.product(range(n), repeat=4):
        dXY, dYZ, dZW = len(Et.basis[(X, Y)]), len(Et.basis[(Y, Z)]), len(Et.basis[(Z, W)])
        if not (dXY and dYZ and dZW): continue
        dXZ, dYW, dXW = len(Et.basis[(X, Z)]), len(Et.basis[(Y, W)]), len(Et.basis[(X, W)])
        for a in range(dXY):
            for b in range(dYZ):
                for c in range(dZW):
                    l = [sum(M[(X, Y, Z)][a][b][i] * M[(X, Z, W)][i][c][o] for i in range(dXZ)) for o in range(dXW)]
                    r = [sum(M[(Y, Z, W)][b][c][j] * M[(X, Y, W)][a][j][o] for j in range(dYW)) for o in range(dXW)]
                    if l != r: bad += 1
    return bad

def iso_checked(Et, nodes, arrows, rels, tmax):
    """round-134 iso, then (only if it says ISO) the associativity check: an ISO on a non-associative table is 'NO:assoc'.
    With the table associative, ISO is a proof: iso finds arrow images killing the child relations and independent mod
    rad^2, so kQ_c/I_c -> E is a surjective unital map between algebras of equal dimension."""
    v = E.iso(Et, nodes, arrows, rels, tmax)
    if v == 'ISO':
        nb = assoc(Et)
        if nb: return 'NO:assoc(%d)' % nb
    return v

TALLY = collections.Counter(); ASSOC = collections.Counter(); PL = collections.Counter(); BAD = []

def one_step(tag, A, k, ch, tmax, Esame=None):
    t0 = time.time()
    nodes, arrows, rels = E.child_data(ch)
    ov = H.own_verdict(A, k)
    Jo = ov['own_Hm1']
    with nolib():
        Eo = OwnEndT(A, k).table().rad()
        v_dir = E.iso(Eo, nodes, arrows, rels, tmax)
        nassoc = assoc(Eo)
        if v_dir == 'ISO' and nassoc: v_dir = 'NO:assoc(%d)' % nassoc
    cE = Eo.cartan()
    cOwnChild = own_cartan(ch); cAlgChild = E.alg_cartan(nodes, arrows, rels)
    cart3 = (cE == cOwnChild == cAlgChild)
    # parent: Own dims vs library Cat basis (library is only compared, never used to build)
    pc = own_cartan(A); Cl = J.Cat(A); parLib = all(len(Cl.basis(x, y)) == pc[(x, y)] for (x, y) in pc)
    v_opp = E.iso(Eo, *E.reverse(nodes, arrows, rels), tmax)
    prof = R143.profile_alg(nodes, arrows, rels) == R143.profile_E(Eo)
    pl = []
    PE = R143.profile_E(Eo)
    for kind, R2 in R143.plants(nodes, arrows, rels):
        pr = 'profNO' if R143.profile_alg(nodes, arrows, R2) != PE else 'profEQ'
        v = E.iso(Eo, nodes, arrows, R2, tmax); pl.append('%s %s %s' % (kind, pr, v)); PL[(kind, pr, v.split(':')[0])] += 1
    # PDROP: parent with one relation generator dropped
    prel = [dict(r) for r in procedure.relationsFrom(A)]; pd = []
    for i in range(len(prel)):
        Ad = ns(A, prel[:i] + prel[i + 1:])
        if own_cartan(Ad) == pc: pd.append('redundant'); continue
        if not H.own_verdict(Ad, k)['own_tilt']: pass   # still a valid planted algebra; tilting not needed for the iso test
        try: v = iso_checked(OwnEndT(Ad, k).table().rad(), nodes, arrows, rels, tmax)
        except AssertionError as e: v = 'NO:assert'
        pd.append(v.split(':')[0] + (':' + v.split(':')[1] if ':' in v else ''))
        PL[('PDROP', v.split(':')[0])] += 1
    # PERR: engine bug planted in one slot with a nonzero ideal (first such slot in sorted order)
    O = H.Own(A); slot = next(((x, y) for x in O.V for y in O.V if x != y and O.I[(x, y)] and O.dim(x, y) < len(O.P[(x, y)])), None)
    perr = None
    if slot is not None:
        Ep = OwnEndT(A, k, perr=slot)
        Cp = Ep.C; changed = any(len(Cp.basis(x, y)) != pc[(x, y)] for (x, y) in pc)
        try: perr = iso_checked(Ep.table().rad(), nodes, arrows, rels, tmax)
        except AssertionError: perr = 'NO:assert'
        perr = '%s->%s dimchg=%s %s' % (slot[0], slot[1], changed, perr)
        PL[('PERR', 'dimchg' if changed else 'nodimchg', perr.split()[-1].split(':')[0])] += 1
    r = dict(step=tag, k=k, J_own=Jo, own_tilt=ov['own_tilt'], dimE=sum(cE.values()), nonassoc=nassoc, cart3=cart3, parentOwnVsLib=parLib, profile=prof,
             dir=v_dir, opp=v_opp, plants=pl, PDROP=pd, PERR=perr, t=round(time.time() - t0, 1))
    print(r, flush=True)
    ASSOC[nassoc] += 1
    TALLY[('J=%d' % Jo, 'tilt %s' % ov['own_tilt'], 'dir ' + v_dir, 'opp ' + v_opp.split(':')[0], 'cart3 %s' % cart3, 'parentOwn=lib %s' % parLib, 'profile %s' % prof)] += 1
    if Jo == 0 and v_dir != 'ISO': BAD.append(tag)
    return Eo

def run_walk(w, tmax):
    S = R143.steps(w); Es = {}
    for d, mv, A, k, ch in S: Es[d] = one_step('%s%d %s' % (w, d, mv), A, k, ch, tmax)
    for i, (d, mv, A, k, ch) in enumerate(S):
        d2 = S[i + 1][0] if i + 1 < len(S) else S[i - 1][0]
        v = E.iso(Es[d2], *E.child_data(ch), tmax); PL[('SWAP', v.split(':')[0])] += 1
        print(dict(SWAP='%s child d%d vs OwnEnd(T) d%d' % (w, d, d2), verdict=v), flush=True)

def run_lna(name, tmax):
    A = nk.LinearNakayamaAlgebra.fromClassName(name)
    print('LNA', name, 'n =', A.quiver.number_of_nodes(), 'relations', len(procedure.relationsFrom(A)))
    for k in sorted(A.quiver.nodes):
        if not mutation.mutationIsPossibleAtVertex(A, k): print('  k=%d gate refuses' % k); continue
        ch = J.child_of(A, k)
        if ch is None or not nx.is_directed_acyclic_graph(ch.quiver): print('  k=%d child illegal or cyclic: skipped' % k); continue
        one_step('%s k%d' % (name, k), A, k, ch, tmax)

if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'; t0 = time.time()
    A0 = nk.LinearNakayamaAlgebra.fromClassName('3060000')   # guard control: the library engine must fail inside nolib()
    with nolib():
        try: J.Cat(A0).basis(1, 5); print('GUARD BROKEN'); sys.exit(1)
        except RuntimeError: print('guard control: library Cat raises inside nolib() -- ok')
    if mode == 'lna': run_lna(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 90)
    else:
        tmax = int(sys.argv[2]) if len(sys.argv) > 2 else 90
        for w in (('b', 'a') if mode == 'all' else (mode,)): run_walk(w, tmax)
    print('TALLY (J own, tilt own, dir, opp, Cartan End(T)=Own(child)=Alg(child), parent Own=lib dims, profile) -> count')
    for kk, v in sorted(TALLY.items(), key=str): print('  ', v, kk)
    print('PLANTS -> count'); [print('  ', v, kk) for kk, v in sorted(PL.items(), key=str)]
    print('End(T) associativity (failing triples -> rows):', dict(ASSOC))
    print('J=0 steps not ISO:', BAD)
    print('time %.0f s' % (time.time() - t0))
