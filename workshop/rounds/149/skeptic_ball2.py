"""Skeptic, round 149 (T5 / H-023): counterexample search per link of the chain on depth-2 F steps out of every LNA
of length n (second steps have NON-monomial, non-LNA acyclic parents -- the region of E-332's walks that E-345 (n <= 6
LNA parents) does not reach).  Per gate-admitted step (A, k) with an acyclic legal child:
  L1/J : own J (E-357 `Own`, toolsmith_homj0.own_verdict) vs library isTiltingAtVertex; S_k = 0 is automatic (acyclic);
  L2-L3/L5 : child ~ End(T)^op?  End(T) on the `Own` engine (E-368), iso_checked (Cartan, irr, Groebner, associativity);
  L4 (derived invariants, the falsifiable form of H-023) : Coxeter polynomial and SNF(C + C^T) of parent and child from
       own Cartan matrices -- must agree on every J = 0 step; on J != 0 steps a difference is the positive control;
  rigidity class of the child (does the Groebner step carry the verdict?): schurian+H_2 = 0 (skeptic_cohom2.run),
       single-diamond (skeptic_lines.analyse: free classes, group), or other.
  --hom : also the full Hom complex H[-2,-1,1,2] of T (round-129 theorist_jsilt.test), the direct check of L2.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_ball2.py n [--plan] [--hom] [first last]"""
import sys, time, collections, warnings
sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, 'workshop/rounds/149')
warnings.simplefilter('ignore')
import networkx as nx, sympy as sp
import toolsmith_ownendt as T
from toolsmith_ownendt import E, H, J, OwnEndT, own_cartan, iso_checked
from quivermutation import nakayama as nk, mutation
import skeptic_cohom2 as C2, skeptic_lines as SL

def invariants(cart, nodes):
    C = sp.Matrix(len(nodes), len(nodes), lambda i, j: cart[(nodes[i], nodes[j])])
    Phi = -C.T * C.inv(); x = sp.Symbol('x')
    from sympy.matrices.normalforms import smith_normal_form
    S = smith_normal_form(C + C.T, domain=sp.ZZ)
    return (sp.Poly(Phi.charpoly(x).as_expr(), x).all_coeffs(), tuple(sorted(abs(S[i, i]) for i in range(len(nodes)))))

def rig(nodes, arrows, rels):
    A = SL.Alg(nodes, arrows, rels)
    mx = max(len(v) for v in A.P.values())
    if mx <= 1:
        r = C2.run(nodes, arrows, rels); return 'schurian H2=%d sm%s' % (r['dimH_Q'], r['smith'])
    try:
        _, _, st, D, mids, W, info, group = SL.analyse(nodes, arrows, rels)
        free = [c for c in info if not c['marked']]
        g = 'torus' if group == 'torus' else 'affine'
        return 'diamond %s free=%d%s' % (g, len(free), ' NONRIGID?' if len(free) >= 2 else '')
    except AssertionError:
        return 'other(max paths %d)' % mx

HOM = False
def step(A, k, tag, out):
    ch = J.child_of(A, k)
    if ch is None or not nx.is_directed_acyclic_graph(ch.quiver): out['skip'] += 1; return None
    Jo = H.own_verdict(A, k)['own_Hm1']; lib = mutation.isTiltingAtVertex(A, k)
    nodes, arrows, rels = E.child_data(ch)
    ip = invariants(own_cartan(A), nodes); ic = invariants(own_cartan(ch), nodes)
    row = dict(J=Jo, lib=lib, inv='same' if ip == ic else 'DIFF')
    if HOM:
        t = H.TH.test(A, k, ch); row['hom'] = 'tilting' if t['tilting'] else 'NOT tilting H=%s' % t['H']
        out[('J=%d' % (Jo > 0), 'full Hom complex: ' + row['hom'].split(' H')[0])] += 1
        if Jo == 0 and not t['tilting']: row['Jdisagree'] = True
    if (Jo == 0) != lib: row['Jdisagree'] = True
    if Jo == 0:
        with T.nolib(): Eo = OwnEndT(A, k).table().rad(); v = iso_checked(Eo, nodes, arrows, rels, 60)
        row['iso'] = v; row['rig'] = rig(nodes, arrows, rels)
    key = ('J=0' if Jo == 0 else 'J!=0', 'lib %s' % lib, 'inv ' + row['inv'], row.get('iso', '-'))
    out[key] += 1
    if Jo == 0: out[('rig', row['rig'])] += 1
    if row.get('Jdisagree') or (Jo == 0 and (row['inv'] == 'DIFF' or row['iso'] != 'ISO')) or 'NONRIGID' in row.get('rig', ''):
        print('FLAG', tag, row, flush=True)
    return ch

if __name__ == '__main__':
    n = int(sys.argv[1]); plan = '--plan' in sys.argv; HOM = '--hom' in sys.argv
    args = [a for a in sys.argv[2:] if a not in ('--plan', '--hom')]
    if HOM:   # power control for the full Hom complex: E-080 (abde = acde, mutate at 4, J != 0 known) must be NOT tilting
        sq = [(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)]; C80 = H.TH.build(sq, [{(0, 2, 4): 1, (1, 3, 4): -1}])
        print('control E-080 @4: full Hom tilting =', H.TH.test(C80, 4, H.TH.child_of(C80, 4))['tilting'], '(expect False)')
    L = nk.LinearNakayamaAlgebra.allOfLength(n)
    lo, hi = (int(args[0]), int(args[1])) if args else (0, len(L))
    t0 = time.time(); out = collections.Counter()
    for idx in range(lo, min(hi, len(L))):
        A0 = L[idx]
        for k1 in sorted(A0.quiver.nodes):
            if not mutation.mutationIsPossibleAtVertex(A0, k1): continue
            out['depth1'] += 1
            if plan: continue
            c1 = step(A0, k1, 'LNA%d F%d' % (idx, k1), out)
            if c1 is None: continue
            for k2 in sorted(c1.quiver.nodes):
                if not mutation.mutationIsPossibleAtVertex(c1, k2): continue
                out['depth2'] += 1
                step(c1, k2, 'LNA%d F%d F%d' % (idx, k1, k2), out)
    print('n = %d, LNAs %d..%d of %d, time %.0f s' % (n, lo, min(hi, len(L)), len(L), time.time() - t0))
    for kk, v in sorted(out.items(), key=str): print('  ', v, kk)
