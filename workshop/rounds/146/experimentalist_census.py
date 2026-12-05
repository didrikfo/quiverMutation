"""Round 146 (experimentalist): E-349's edge census on a lone-3 key class read from experimentalist_scan.py output.  Repo root:
  timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_census.py N H
For the class of lone(N, H) (all shards of workshop/rounds/146/data/nN_hH_s*.npy): image keys key(N-1, m[1:]) by K (-> K0),
then for each family rules / mut / der (rounds/135 `kinds`, rounds/123 move set) the directed key-changing edges grouped as
both ends K >= 1 / K = 0 -> K >= 1 / K >= 1 -> K = 0 / both K = 0, with boundary head shapes (m[:4] -> r[:4]) and the count of
boundary edges whose tail m[4:] changes.  Power: the same census with the planted tail-deletion label key(N-1, m[:-1]) and with
a shuffled image label (both >= 1 column only).  Moves out of the key class are counted (must be 0).
"""
import sys, os, glob, time, random, collections
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '135')); sys.path.insert(0, os.path.join(HERE, '..', '123')); sys.path.insert(0, os.path.join(HERE, '..', '117'))
import experimentalist_boundary as B
E = B.E
N = None


def _work(rows):
    out = []
    for m in rows:
        out.append((m, E.key(N - 1, m[1:]), E.key(N - 1, m[:-1]), B.kinds(N, m, 'der')))
    return out


def main(n, h):
    global N; N = n; t = time.time()
    cls = sorted({tuple(int(x) for x in r) for f in glob.glob(os.path.join(HERE, 'data', 'n%d_h%d_s*.npy' % (n, h))) for r in np.load(f)})
    with Pool(4) as p: res = [x for c in p.map(_work, [cls[i::64] for i in range(64)]) for x in c]
    S = set(cls); img = {}; tail = {}; ids = {}; tids = {}; K = {m: E.Kof(m, n) for m in cls}; adj = {}
    for m, ik, tk, nb in res:
        img[m] = ids.setdefault(ik, len(ids)); tail[m] = tids.setdefault(tk, len(tids)); adj[m] = nb
    law = min(h, n - 4 - h)
    print('n=%d h=%d (law K0=%d): %d class rows, %d image keys, %d tail keys  %.0fs' % (n, h, law, len(cls), len(ids), len(tids), time.time() - t), flush=True)
    tab = collections.defaultdict(collections.Counter)
    for m in cls: tab[K[m]][img[m]] += 1
    split = [k for k in tab if len(tab[k]) > 1 and k >= 1]
    print(' image keys by K:', '; '.join('K%d %s' % (k, dict(sorted(c.items()))) for k, c in sorted(tab.items())))
    print(' largest K >= 1 with >= 2 image keys (K0): %s; K with 1 key above it: %s' % (max(split) if split else None,
          all(len(tab[k]) == 1 for k in tab if split and k > max(split))))
    rnd = random.Random(146); sh = list(img.values()); rnd.shuffle(sh); shuf = dict(zip(img.keys(), sh))
    out_of_class = sum(1 for m in cls for r, kd in adj[m] if r not in S)
    for fam, allowed in (('rules', {'rules'}), ('mut', {'rules', 'edge', 'double'}), ('der', {'rules', 'edge', 'double', 'strip'})):
        cnt = collections.Counter(); shapes = collections.Counter(); tailchg = 0; ctl = collections.Counter(); free = collections.Counter()
        for m in cls:
            for r, kd in adj[m]:
                if kd not in allowed or r not in S or r == m: continue
                both = K[m] >= 1 and K[r] >= 1
                if both: ctl['tail'] += tail[m] != tail[r]; ctl['shuf'] += shuf[m] != shuf[r]
                if img[m] == img[r]: continue
                g = 'both>=1' if both else 'both0' if K[m] == 0 and K[r] == 0 else '0->1+' if K[m] == 0 else '1+->0'
                cnt[g] += 1
                if g in ('0->1+', '1+->0'):
                    shapes['%s->%s %s' % (''.join(map(str, m[:4])), ''.join(map(str, r[:4])), kd)] += 1; tailchg += m[4:] != r[4:]
                    free[K[r] if K[m] == 0 else K[m]] += 1
        print(' %-5s key-changing edges: both K>=1 %d | K=0 -> K>=1 %d | K>=1 -> K=0 %d | both K=0 %d ; boundary shapes %s, free-end K %s,'
              ' tail changed %d | controls on both-K>=1 edges: tail-deletion label %d, shuffled image label %d'
              % (fam, cnt['both>=1'], cnt['0->1+'], cnt['1+->0'], cnt['both0'], dict(shapes), dict(free), tailchg, ctl['tail'], ctl['shuf']), flush=True)
    # planted boundary error: give ONE K >= 1 row that has a K = 0 mut-neighbour a fresh image label; the boundary count must see it
    pl = next((m for m in cls if K[m] >= 1 and any(r in S and K[r] == 0 and kd != 'strip' for r, kd in adj[m])), None)
    if pl is not None:
        lab2 = dict(img); lab2[pl] = -1; seen = 0
        for m in cls:
            for r, kd in adj[m]:
                if kd != 'strip' and r in S and r != m and (K[m] == 0) != (K[r] == 0) and lab2[m] != lab2[r] and pl in (m, r): seen += 1
        print(' planted boundary error at %s (K=%d): mut boundary edges touching it now key-changing: %d' % (''.join(map(str, pl)), K[pl], seen))
    print(' moves leaving the key class: %d   %.0fs' % (out_of_class, time.time() - t))


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
