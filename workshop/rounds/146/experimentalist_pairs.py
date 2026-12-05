"""Round 146 (experimentalist), referee item 2: boundary key-changing edges counted two ways, as move instances
(every entry of rounds/135 `kinds(n, m, 'der')`, the convention of E-349 and of experimentalist_census.py) and as
distinct directed (m, r) row pairs.  Repo root:
  timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_pairs.py N H
n = 13: class from rounds/123 `keyclass` (library); n = 15, 17: from workshop/rounds/146/data/nN_hH_s*.npy.
Only K = 0 sources are walked (the census found 0 edges K >= 1 -> K = 0).  Key printed: shape m[:4]->r[:4] kind:
instances / distinct pairs / max multiplicity / sources (distinct m) / head-fixed rows with that head.
"""
import sys, os, glob, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '135')); sys.path.insert(0, os.path.join(HERE, '..', '123')); sys.path.insert(0, os.path.join(HERE, '..', '117'))
import experimentalist_boundary as B
E = B.E


def main(n, h):
    if n == 13: cls = sorted(E.keyclass(n, h)[0])
    else: cls = sorted({tuple(int(x) for x in r) for f in glob.glob(os.path.join(HERE, 'data', 'n%d_h%d_s*.npy' % (n, h))) for r in np.load(f)})
    S = set(cls); K = {m: E.Kof(m, n) for m in cls}; img = {}
    def ik(m):
        if m not in img: img[m] = E.key(n - 1, m[1:])
        return img[m]
    inst = collections.Counter(); pairs = collections.defaultdict(collections.Counter); src = collections.defaultdict(set)
    for m in cls:
        if K[m] != 0: continue
        for r, kd in B.kinds(n, m, 'der'):
            if r in S and r != m and K[r] >= 1 and ik(r) != ik(m):
                s = '%s->%s %s' % (''.join(map(str, m[:4])), ''.join(map(str, r[:4])), kd)
                inst[s] += 1; pairs[s][(m, r)] += 1; src[s].add(m)
    heads = collections.Counter(m[:4] for m in cls)
    print('n=%d h=%d: %d class rows; boundary instances %d, distinct pairs %d' % (n, h, len(cls), sum(inst.values()), sum(len(p) for p in pairs.values())))
    for s in sorted(inst):
        hd = tuple(int(c) for c in s[:4])
        print('  %s: %d inst / %d pairs / mult max %d / %d sources / %d rows with head %s'
              % (s, inst[s], len(pairs[s]), max(pairs[s].values()), len(src[s]), heads[hd], s[:4]))


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
