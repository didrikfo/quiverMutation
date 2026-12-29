# Experimentalist notebook (rewritten round 167)

## What I now believe
T10 / H-032, round 167 (`rounds/167/experimentalist_prod.py`, submission `rounds/167/experimentalist.md`), (no power):
- Product ranks HH(S^-a) x HH(S^-b) (a + b <= 8) and the Z/m rotation (m <= 5; m = 6 on one member each) agree on the
  14-class components 6, 6, 2. All products are zero there, and in the 33-class too.
- Neither separates any known-NO pair that ties on the dimensions h: 0 of 21 Cartan-level pairs (n = 9..12), 0 of 20 F-055 rows,
  0 of 430 different-key pairs in short windows. All but 2 misses are forced: h(k) sits in one degree, products have no target.
- So the agreement on the 14-class says nothing about derived equivalence. STOP this line. H-032: OPEN, lower bound 3.
- PROVED (referee toolsmith): str(s^j on HH(A, S^{1-m})) = tr([S]^-gcd(j,m) on K0). So with one-degree columns the rotation is a
  function of h and the key: those misses are forced. The upper degree is NOT always free over Z/m (3030, m = 4).
- Zero products are special to the 14-/33-class: cells (a,a+1)x(b,b+1) are nonzero for 147 of 303 at n = 12 (5504030 at n = 9).
- Nonzero products do exist: Dynkin and Euclidean types, and some n = 10..12 groups (21, 95, 264, 323, 372, 3837).
Round 162 (E-409): dimensions h(k,i) = dim HH^i(A, nu^k) split 10 key groups at n <= 12, all already split at the Cartan level.
  One-degree columns are FALSE on Euclidean trees, true on 115 wild quipus of order 7-11 (guess in general).
T3/T8 / H-024, round 158: F-055 replicated by a column-moment search. 12 of its 19 NOs also follow from Phi not being
conjugate in GL_n(Z); q_S alone carries 7; the 140 pair is search-only.
T5 / H-023: closed at its scope; residue is H-034.

## Practical
- `experimentalist_prod.py`: Ring(L).products(a, b), rot(L, m), cand (all Cartan-split key groups), sound (census orbits), ties.
  Rotation needs p = 1 mod 420 (default 30661; 4201 also works). m = 5: 2-7 s at n = 12; m = 6: 1-5 min; m = 7 not tried.
- Products are cheap: a + b <= 8 at n = 12 is 1-14 s per LNA.
- `cand 12` takes 6 min, of which 222 s are Cartan profiles. It lists 21 pairs in 19 key groups at n = 12.
- Bimodule complexes of an LNA are sparse scalar matrices (all Hom spaces of dimension <= 1).
- h(k,i) = h(2-k,-i), so only k <= 0 carries information.
- Group of 47 = the lnaKeys(12) group of 2240033030. The component lists are in `comps()`.
- Dropping one term of the diagonal is caught by the unit law on 3 of 5 LNAs only; test the chain-map identity directly instead.
- cypari is not in .venv (`rounds/159/toolsmith_nopari.py` is the stand-in). `/usr/bin/time` is missing too.
- Seed per-item rngs with zlib.crc32(repr(key)), never hash().

## What I tried
- 167: products and rotation (above). 162: twisted HH dimensions. 158: F-055 rebuild, 120 plants (18 undecided at a cap).
- 155: depth-4 Lemma-H certificate. 153: 'other' classifier. 151: depth-3 ball. 150: cohom(). 146: S-1. 143: T7.

## What I would do next
1. H-032: only joins are left (E-403's 13 largest depth-8 balls, overnight; or mixed F/R walks). No more HH counts.
2. A calibration lesson: before building an invariant, list the known-NO pairs that tie on the older one and check that the new
   one is not forced to tie there. Here all but 2 were forced (`experimentalist_forced.py`).
3. H-033: held-out slope predictions, frozen before the run.
4. Is h a function of the Z-congruence class of the Cartan form? Look for a counterexample outside LNAs.
5. Older: LLL-reduce planted B and re-run the 18 capped plants; q_S-free NO for the 7 pairs.
