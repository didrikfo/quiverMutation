"""Round 146 (experimentalist): fast lone-3 key-class scan for S-1 / H-026 at n = 17 (35 357 670 rows = Catalan(16)).  Repo root:
  timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py plan N              # time 1 of 64 shards, count rows
  timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py run N LO HI [S=64]  # shards LO..HI-1 of S, 4 processes
  timeout 10m .venv/bin/python workshop/rounds/146/experimentalist_scan.py check N             # library-vs-own enumeration and key filter (n <= 13)
Rows are the library's relation-length rows (m[a-1] = arrow length of the relation starting at vertex a, 0 = none), enumerated
here directly: starts and ends strictly increasing (no nesting), each relation of length >= 2, end <= n.  Sharded by the
decisions at vertices 1..4.  Key filter: charpoly(Phi)(x) = det(x C^T + C) (det C = 1), batched float det at x = 2, 3, -2
against every lone-3 target key (h = 0 .. (n-5)//2 ... n-4); survivors are re-keyed exactly with rounds/123 `key`.
Class rows of each h go to workshop/rounds/146/data/n{N}_h{H}_s{LO}-{HI}.npy (int8 arrays, one row per line, no digit-joining).
"""
import sys, os, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '123')); sys.path.insert(0, os.path.join(HERE, '..', '117'))
import experimentalist_classlevel as E
XS = (2.0, 3.0, -2.0)


def prefixes(n, depth=4):
    out = []
    def rec(a, last, cur):
        if a > min(depth, n - 2): out.append((a, last, tuple(cur))); return
        rec(a + 1, last, cur + [0])
        for e in range(max(a + 2, last + 1), n + 1): rec(a + 1, e, cur + [e - a])
    rec(1, 0, []); return out


def rows_from(n, a0, last0, pre):
    out = []; L = n - 2; cur = list(pre) + [0] * (L - len(pre))
    def rec(a, last):
        if a > L: out.append(tuple(cur)); return
        cur[a - 1] = 0; rec(a + 1, last)
        for e in range(max(a + 2, last + 1), n + 1):
            cur[a - 1] = e - a; rec(a + 1, e)
        cur[a - 1] = 0
    rec(a0, last0); return out


def cartans(n, R):
    """R: (B, n-2) int array -> (B, n, n) Cartan matrices identical to E.cartan."""
    B = len(R); a = np.arange(1, n - 1)
    ends = np.where(R > 0, R + a, n + 1).astype(np.int64)
    ends = np.concatenate([ends, np.full((B, 2), n + 1)], axis=1)
    stop = np.minimum.accumulate(ends[:, ::-1], axis=1)[:, ::-1]          # stop[s-1] = min end of relations starting >= s
    t = np.arange(1, n + 1)[None, :, None]; s = np.arange(1, n + 1)[None, None, :]
    return ((t >= s) & (t <= np.minimum(n, stop[:, None, :] - 1))).astype(np.float64)


def evals(n, R):
    C = cartans(n, R); CT = np.transpose(C, (0, 2, 1))
    return np.stack([np.linalg.det(x * CT + C) for x in XS], axis=1)


def targets(n):
    T = {}
    for h in range(0, n - 3):
        k = E.key(n, E.lone(n, h)); T.setdefault(k, []).append(h)
    return {k: (hs, np.array([np.polyval(k, x) for x in XS])) for k, hs in T.items()}


def work(args):
    n, job = args; a0, last0, pre = job; T = targets(n)
    rows = rows_from(n, a0, last0, pre); hits = {}; nrows = len(rows)
    for i in range(0, nrows, 100000):
        R = np.array(rows[i:i + 100000], dtype=np.int64); V = evals(n, R)
        for k, (hs, tv) in T.items():
            idx = np.nonzero(np.all(np.abs(V - tv) <= 1e-7 * np.maximum(1, np.abs(tv)), axis=1))[0]
            for j in idx:
                r = tuple(int(x) for x in R[j])
                if E.key(n, r) == k: hits.setdefault(min(hs), []).append(r)
    return nrows, hits


def run(n, lo, hi, S):
    t = time.time(); P = prefixes(n); jobs = [(n, P[i]) for i in range(len(P)) if lo <= i % S < hi]
    with Pool(4) as p: res = p.map(work, jobs, chunksize=1)
    tot = sum(r[0] for r in res); allh = {}
    for _, hits in res:
        for h, v in hits.items(): allh.setdefault(h, []).extend(v)
    os.makedirs(os.path.join(HERE, 'data'), exist_ok=True)
    for h, v in sorted(allh.items()):
        np.save(os.path.join(HERE, 'data', 'n%d_h%d_s%d-%d.npy' % (n, h, lo, hi)), np.array(sorted(v), dtype=np.int8))
    print('n=%d shards %d-%d of %d (%d prefix jobs): %d rows scanned; class rows by h %s  %.0fs'
          % (n, lo, hi, S, len(jobs), tot, {h: len(v) for h, v in sorted(allh.items())}, time.time() - t), flush=True)


if __name__ == '__main__':
    mode, n = sys.argv[1], int(sys.argv[2])
    if mode == 'plan':
        t = time.time(); P = prefixes(n); print('n=%d: %d prefix jobs' % (n, len(P)))
        t = time.time(); r = work((n, P[0])); print('largest-ish job 0: %d rows, %.1fs' % (r[0], time.time() - t))
        t = time.time(); tot = sum(len(rows_from(n, *p)) for p in P[1::max(1, len(P) // 20)]); te = time.time() - t
        print('20-job sample enumeration %.1fs, %d rows' % (te, tot))
    elif mode == 'check':
        from quivermutation import nakayama
        lib = set(nakayama.allRelationLengths(n)); own = [r for p in prefixes(n) for r in rows_from(n, *p)]
        print('n=%d: library %d rows, own %d rows, own distinct %d, equal sets %s' % (n, len(lib), len(own), len(set(own)), set(own) == lib))
        R = np.array(own[:3000]); V = evals(n, R); bad = 0
        for j, r in enumerate(own[:3000]):
            k = E.key(n, r); bad += not np.allclose(V[j], [np.polyval(k, x) for x in XS], rtol=1e-9)
            bad += not np.array_equal(cartans(n, R[j:j + 1])[0], E.cartan(n, r))
        print('det(xC^T+C) == charpoly(x) and cartan == E.cartan on 3000 rows: %d failures' % bad)
    else:
        run(n, int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 64)
