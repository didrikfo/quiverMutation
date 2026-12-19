# Copied verbatim from the r159 skeptic referee check (scratchpad sk/skcheck.py); run from the repo root: theorist_unique.py n
# Referee check for r159 theorist: (1) minimized cone C has the same terms as y (independent of homotopy code);
# (2) iso(C, z) over ALL listed objects z at all window shifts: exactly one z (= target) should pass.
import sys, time
n = sys.argv[1]
src = open('workshop/rounds/159/theorist_mutcheck.py').read().split('# ---------------- the test on every distinct step')[0]
sys.argv = ['x', n]; g = {'__name__': 'sk'}; exec(src, g)
A, cxof, shiftC, cone, minimize, dsq, approx, build_map, iso, geq = (g[k] for k in 'A cxof shiftC cone minimize dsq approx build_map iso geq'.split())
objs, N, W, steps = g['objs'], g['N'], g['W'], g['steps']
sig = lambda X: tuple(sorted((k, tuple(sorted(v))) for k, v in X[0].items() if v))
cands = [(r, a) for r in range(N) for a in range(-W, W + 1)]
tot_sig = tot_unique = 0
for (T, T2) in steps.values():
    side = 'L' if geq(T, T2) and not geq(T2, T) else 'R'
    D = [x for x in T if x in T2]; U = [x for x in T if x not in T2][0]; y = [x for x in T2 if x not in T][0]
    Uc, Ds = cxof(U), [cxof(x) for x in D]
    ch, ok = approx(Uc, Ds, side); Dp, F = build_map(Uc, Ds, ch, side)
    C = minimize(A, cone(A, Uc, Dp, F) if side == 'L' else cone(A, Dp, Uc, F))
    tgt = (y[0], y[1]) if side == 'L' else (y[0], y[1] + 1)
    same = sig(C) == sig(minimize(A, cxof(tgt)))
    passes = [z for z in cands if iso(C, cxof(z))]
    tot_sig += same; tot_unique += passes == [tgt]
    print(U, '->', y, side, 'terms equal:', same, '| iso passes:', passes, 'target', tgt); sys.stdout.flush()
print('n', n, 'terms equal %d/%d, iso unique & correct %d/%d, over %d candidates [%.0fs]' % (tot_sig, len(steps), tot_unique, len(steps), len(cands), time.time() - g['t0']))
