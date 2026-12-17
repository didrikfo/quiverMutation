"""Round 157 (skeptic), answer to referee item 3: a control that sees the planted bug "binomial relations dropped".
For each child (22 hits + F-059's 16 E-357 rows) take the exactly certified point of skeptic_iso.find_iso, and for every
binomial relation r and every arrow b occurring in exactly one of r's two terms, double the image of b (one plant per
(r, b) pair, deduplicated by the set of doubled arrows = {b}).  Monomial relations stay 0 (images only rescaled) and
SPAN is unchanged (rescaling); the plant is truth-NO iff some binomial relation is nonzero at it, which is checked
directly (the 'truth' column) in Fractions before either verifier runs.
Reported: real verifier (REL expected), planted bug 'binom' (YES expected = bug unseen by this plant would be a miss).
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/157/skeptic_binctl.py
"""
import sys, random, collections
from fractions import Fraction
sys.path.insert(0, 'workshop/rounds/157')
import skeptic_iso as S
ET = S.ET

def certified_point(tab, nodes, arrows, rels):
    got = {}
    orig = S.certify
    def rec(tab_, arrows_, rels_, X):
        f = orig(tab_, arrows_, rels_, X)
        if not f and 'pt' not in got: got['pt'] = {a: list(v) for a, v in X.items()}
        return f
    S.certify = rec
    try: v = S.find_iso(tab, nodes, arrows, rels, random.Random(157))
    finally: S.certify = orig
    return v, got.get('pt')

def run(label, A, k, ch, tally):
    nodes = sorted(ch.quiver.nodes); arrows = sorted(ch.quiver.edges(keys=True))
    rels = [dict(r) for r in S.procedure.relationsFrom(ch)]; tab = S.Tab(ET.EndTab(A, k).table())
    v, pt = certified_point(tab, nodes, arrows, rels)
    assert v == 'YES' and pt is not None, (label, v)
    binoms = [r for r in rels if len(r) == 2]
    cand = set()
    for r in binoms:
        (p, _), (q, _) = r.items()
        for b in set(p) ^ set(q): cand.add(b)
    res = collections.Counter()
    for b in sorted(cand, key=repr):
        X = dict(pt); X[b] = [2 * t for t in pt[b]]
        truth = any(any(t != 0 for t in S.evalrel(tab, X, {pp: Fraction(c) for pp, c in r.items()}, Fraction(0)))
                    for r in binoms)
        mono_ok = all(all(t == 0 for t in S.evalrel(tab, X, {pp: Fraction(c) for pp, c in r.items()}, Fraction(0)))
                      for r in rels if len(r) == 1)
        assert mono_ok
        S.BROKEN[0] = None; real = S.certify(tab, arrows, rels, X) or 'YES'
        S.BROKEN[0] = 'binom'; bug = S.certify(tab, arrows, rels, X) or 'YES'
        S.BROKEN[0] = None
        res[('truth NO' if truth else 'truth YES (binomials still hold)', 'real ' + real, 'binom-bug ' + bug)] += 1
    for kk, c in res.items(): tally[kk] += c
    tally[('children with a binomial relation',)] += bool(binoms)
    print('%-28s binomials %2d  plants %2d  %s' % (label, len(binoms), sum(res.values()), dict(res)), flush=True)

def main():
    tally = collections.Counter()
    for name, word, cls in S.HITS:
        A, k, ch = S.step(name, word); run('%s %s' % (name, word), A, k, ch, tally)
    for w in ('b', 'a'):
        for d, mv, A, k, ch in ET.steps(w): run('E-357 %s%d %s' % (w, d, mv), A, k, ch, tally)
    for kk, c in sorted(tally.items(), key=str): print('  %5d  %s' % (c, kk))

if __name__ == '__main__':
    main()
