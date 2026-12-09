"""Theorist, round 149 (T5 / H-023): print the child kQ_c/I_c at the E-368 rows b5, a4, a5 (and any row given):
arrows, relations, the slots of dimension >= 2 with their path spaces, and the factorisation profile on them.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/149/theorist_dump.py b5 a4 a5"""
import sys
sys.path.insert(0, 'workshop/rounds/145')
import toolsmith_ownendt as T
from toolsmith_ownendt import E, R143
def main(tags):
    for tag in tags:
        w, d = tag[0], int(tag[1:])
        for dd, mv, A, k, ch in R143.steps(w):
            if dd != d: continue
            nodes, arrows, rels = E.child_data(ch)
            al = E.TH.Alg(len(nodes), arrows, rels)
            C = E.alg_cartan(nodes, arrows, rels)
            print('=== %s %s k=%d  n=%d  arrows=%d  dim=%d' % (tag, mv, k, len(nodes), len(arrows), sum(C.values())))
            print(' arrows:', sorted((a[0], a[1]) for a in arrows))
            print(' relations:')
            for r in rels: print('   ', {tuple((a[0], a[1]) for a in p): c for p, c in r.items()})
            print(' Hom dims (x->y, off-diagonal, nonzero):', {xy: v for xy, v in sorted(C.items()) if v and xy[0] != xy[1]})
            P = R143.profile_alg(nodes, arrows, rels)
            for (x, z), v in sorted(C.items()):
                if v >= 2 and x != z:
                    print(' slot', (x, z), 'dim', v, 'std', [tuple(a[1] for a in p) for p in al.std(x, z)],
                          'profile', {y: P[(x, y, z)] for (xx, y, zz) in P if (xx, zz) == (x, z)})
main(sys.argv[1:] or ['b5', 'a4', 'a5'])
