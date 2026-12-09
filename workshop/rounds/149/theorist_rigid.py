"""Theorist, round 149 (T5 / H-023, E-371's open rows b5, a4, a5): machine check of the hand classification.

For each row the hand argument (rounds/149/theorist.md) says: every algebra B = kQ_c/I' with the child's quiver (irr),
Cartan matrix and factorisation profile is kQ_c/I_par for a parameter `par`; the label-preserving automorphisms of kQ_c
(torus, plus beta -> beta + t*gamma.delta at a4) act on `par`; the profile excludes the degenerate values.
  b5, a5: one parameter lam in k* (the common kernel line in the 2-dim slot), one orbit  -> rigid.
  a4    : two lines in Hom(3,6) = <beta, gamma.delta>: m = ker(- . w) (w = 6->7->8->9), l1 = ker(alpha . -);
          orbits with both finite: m != l1 (the truth) and m = l1 -> NOT rigid: the second orbit has the same Cartan,
          irr and profile and is not isomorphic (invariant: ker(Hom(1,3) . -) = ker(- . Hom(6,9)) inside Hom(3,6)).
Here each parameter value is built as relations on the child quiver and compared with the true End(T) (own engine, E-368):
Cartan, irr (inside E.iso), profile (round 143), and the iso verdict (Cartan -> irr -> Groebner).  Expected: same-orbit
values ISO; degenerate values profile-NO; mismatched lines Cartan-NO; a4's m = l1 values profile-EQ and NO:groebner.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_rigid.py [tmax]"""
import sys, time
from fractions import Fraction as F
sys.path.insert(0, 'workshop/rounds/145')
import toolsmith_ownendt as T
from toolsmith_ownendt import E, R143, OwnEndT

def A_(x, y): return (x, y, 0)
def P(*vs): return tuple(A_(vs[i], vs[i + 1]) for i in range(len(vs) - 1))
def rel(*terms):  # terms: (coef, path)
    d = {}
    for c, p in terms:
        if c: d[p] = d.get(p, 0) + c
    return d

def fam_b5(lam, lam2=None):
    """b5: diamond 11 -> {4, 6} -> 7, tail 5 -> 11, 7 -> 3.  lam = None means the line <p6> ('inf')."""
    lam2 = lam if lam2 is None else lam2
    def line(pre, post, l):
        if l is None: return rel((1, pre + P(11, 6, 7) + post))
        return rel((1, pre + P(11, 4, 7) + post), (l, pre + P(11, 6, 7) + post))
    return [line(P(5, 11), (), lam), rel((1, P(7, 3, 2, 1))), rel((1, P(8, 5, 11, 4))), rel((1, P(8, 5, 11, 6))),
            rel((1, P(10, 9, 8, 5, 11))), line((), P(7, 3), lam2)]

def fam_a5(lam, lam2=None):
    """a5: diamond 3 -> {4, 1} -> 6, tail 5 -> 3, 6 -> 7 -> 8 -> 9."""
    lam2 = lam if lam2 is None else lam2
    def line(pre, post, l):
        if l is None: return rel((1, pre + P(3, 1, 6) + post))
        return rel((1, pre + P(3, 4, 6) + post), (l, pre + P(3, 1, 6) + post))
    return [rel((1, P(2, 5, 3))), line((), P(6, 7, 8, 9), lam2), line(P(5, 3), (), lam), rel((1, P(8, 9, 10, 11)))]

def fam_a4(mu, nu):
    """a4: beta = 3->6 (arrow), gamma.delta = 3->4->6; alpha = 1->3, eps = 5->3, w = 6->7->8->9.
    m = <beta.w + mu gamma.delta.w>, l5 = eps.m-line, l1 = <alpha.beta + nu alpha.gamma.delta>; None = the line <gamma.delta>.
    When m = l1 the slot (1, 9) is not killed by the two lines and alpha.gamma.delta.w is added (Cartan (1, 9) = 0)."""
    def line(pre, post, l):
        if l is None: return rel((1, pre + P(3, 4, 6) + post))
        return rel((1, pre + P(3, 6) + post), (l, pre + P(3, 4, 6) + post))
    R = [line(P(1, 3), (), nu), rel((1, P(2, 5, 3))), line((), P(6, 7, 8, 9), mu), line(P(5, 3), (), mu),
         rel((1, P(8, 9, 10, 11)))]
    if mu == nu: R.append(rel((1, P(1, 3, 4, 6, 7, 8, 9))))
    return R

CASES = {
    'b5': (2, 'b', fam_b5, [('truth lam=1', (1,)), ('lam=2', (2,)), ('lam=-3', (-3,)), ('lam=1/2', (F(1, 2),)),
                            ('degenerate lam=0', (0,)), ('degenerate lam=inf', (None,)), ('mismatch 1|2', (1, 2))]),
    'a5': (5, 'a', fam_a5, [('truth lam=1', (1,)), ('lam=2', (2,)), ('lam=-1/3', (F(-1, 3),)),
                            ('degenerate lam=0', (0,)), ('degenerate lam=inf', (None,)), ('mismatch 1|2', (1, 2))]),
    'a4': (4, 'a', fam_a4, [('truth mu=1 nu=0', (1, 0)), ('mu=2 nu=0', (2, 0)), ('mu=1 nu=5', (1, 5)),
                            ('mu=-1 nu=3', (-1, 3)), ('mu=0 nu=1', (0, 1)),
                            ('COINCIDENT mu=nu=1', (1, 1)), ('COINCIDENT mu=nu=0 (monomial)', (0, 0)),
                            ('COINCIDENT mu=nu=3', (3, 3)),
                            ('degenerate mu=inf', (None, 0)), ('degenerate nu=inf', (1, None))]),
}

if __name__ == '__main__':
    tmax = int(sys.argv[1]) if len(sys.argv) > 1 else 90; t00 = time.time()
    for tag in ('b5', 'a4', 'a5'):
        d, w, fam, vals = CASES[tag]
        d = int(tag[1:])
        for dd, mv, A, k, ch in R143.steps(w):
            if dd != d: continue
            nodes, arrows, rels = E.child_data(ch)
            with T.nolib(): Eo = OwnEndT(A, k).table().rad()
            C0 = E.alg_cartan(nodes, arrows, rels); P0 = R143.profile_alg(nodes, arrows, rels); PE = R143.profile_E(Eo)
            # the hand presentation of the truth must be the child's ideal
            assert E.alg_cartan(nodes, arrows, fam(*vals[0][1])) == C0 and R143.profile_alg(nodes, arrows, fam(*vals[0][1])) == P0
            print('=== %s %s k=%d  End(T) own: assoc-fail %d, Cartan(End T) = child %s, profile(End T) = child %s'
                  % (tag, mv, k, T.assoc(Eo), Eo.cartan() == C0, PE == P0), flush=True)
            for name, par in vals:
                R = fam(*par)
                cart = E.alg_cartan(nodes, arrows, R) == C0
                prof = R143.profile_alg(nodes, arrows, R) == P0
                t0 = time.time(); v = E.iso(Eo, nodes, arrows, R, tmax)
                print('  %-32s Cartan %-5s profile %-5s verdict %-14s (%.1f s)' % (name, cart, prof, v, time.time() - t0),
                      flush=True)
    print('time %.0f s' % (time.time() - t00))
