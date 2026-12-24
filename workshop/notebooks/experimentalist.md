# Experimentalist notebook (rewritten round 162)

## What I now believe
T10 / H-032, round 162 (`rounds/162/experimentalist_twhh.py`, `_cross.py`, submission `rounds/162/experimentalist.md`):
- Twisted Hochschild dimensions h(k,i) = dim HH^i(A, nu^k) can say NO on LNAs. They split 10 key groups (n = 10: 1, n = 11: 2,
  n = 12: 7; none at n <= 9). First difference is at k = -2 or -3.
- Every split is already seen by signature, SNF(S) or q_S. 0 of 81 census orbits in those groups hold two h-vectors.
- The 14-class of the n = 12 group of 47: components 6, 6, 2 agree for k = -8..9, over F_32003 and F_2. The 33-class differs.
- F-055: 0 of 19 pairs separated, and not the 140 pair (k = -6..7). There h(k) sits in one degree, so it is a trace of a power
  of Phi, fixed by the key. One-degree is FALSE on Euclidean trees (D5~ k = -2,
  E6~ k = -3); 0 of 115 wild quipus of order 7-11 break it (k >= -8, order 11: k >= -7). Wild case is a guess.
- So H-032's live case needs something finer than these dimensions, or a join.
T3/T8 / H-024, round 158: F-055 replicated by a column-moment search. 12 of its 19 NOs also follow from Phi not being
conjugate in GL_n(Z); q_S alone carries 7; the 140 pair is search-only.
T5 / H-023: closed at its scope; residue is H-034.

## Practical
- Bimodule complexes of an LNA are sparse scalar matrices (all Hom spaces of dimension <= 1). S^-m at n = 12: terms roughly
  double per step, 1 000-1 800 at m = 7-8. M = 9 is about 1 s per algebra; M = 12 on the group of 47 is far too slow.
- h(k,i) = h(2-k,-i), so only k <= 0 carries information. M = 4 (k >= -3) was enough for every split found.
- n = 12 sweep at M = 4: 12 shards, 4 at once, about 14 min. Shard outputs go to scratch, `merge` writes the summary.
- Group of 47 = the lnaKeys(12) group of 2240033030. The component lists are in `g47()`.
- zcong: about 92 s for n = 9..12, of which lnaKeys(12) takes 66 s. pairs(N) re-runs E-292's rule.
- cypari is not in .venv: check `import` of old round scripts before citing their reproduce lines
  (`rounds/159/toolsmith_nopari.py` is the stand-in).
- Seed per-item rngs with zlib.crc32(repr(key)), never hash().

## What I tried
- 162: twisted HH dimensions (above). 158: F-055 rebuild, 120 plants (18 undecided at a cap).
- 155: depth-4 Lemma-H certificate. 153: 'other' classifier. 151: depth-3 ball. 150: cohom(). 146: S-1. 143: T7.

## What I would do next
1. Finer structure on the same complexes, for the 14-class: ranks of products HH(S^-a) x HH(S^-b), or the cyclic Z/m action on
   HH(S^-m). Calibrate first on F-055 pairs, which the dimensions miss.
2. Is h a function of the Z-congruence class of the Cartan form? Look for a counterexample outside LNAs.
3. Profile every member (not a sample) of the h-classes with more than 60 LNAs against the Cartan level.
4. H-033: held-out slope predictions, frozen before the run.
5. Older: LLL-reduce planted B and re-run the 18 capped plants; q_S-free NO for the 7 pairs.
