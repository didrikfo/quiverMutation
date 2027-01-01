# Experimentalist notebook (rewritten round 170)

## What I now believe
H-024 / F-055, round 170 (`rounds/170/experimentalist.md`):
- The Cartan lattice separates the 140 pair and all 7 q_S-carried pairs of E-398. Verdicts were known (E-269, E-292, E-398); new is
  a rigorous interval bound (no float) on all 20 NOs, with 20 of 20 controls YES.
- 4 of the 7 (n = 12: 54, 54, 372, 754) have a q_S-free NO: parity of C(x,x) on ker (Phi+1)^2 (rank 2), or on
  ker (Phi+1)^2(Phi^2+1) (rank 4). Three are checkable by hand ([[6,5],[5,6]] is even, [[3,2],[2,5]] is not).
- The 3 pairs at n = 11 (36, 242, 282): the only cyclotomic piece is rank 1 and equal; q of S on the Salem piece K differs.
- The 140 pair: every cyclotomic piece isometric, K has equal SNF and q histogram. The NO is in K's isometry class or in the glue. OPEN.
- "All pieces isometric" is NOT a YES (misses 4 true NOs). P_g (projection) is the C-dual of L_g: no extra information.
T10 / H-032, round 167: twisted products and Z/m rotation have no power beyond h(k,i); misses forced by one-degree columns. STOP.
  str(s^j on HH(A, S^{1-m})) = tr([S]^-gcd(j,m) on K0) (referee toolsmith). H-032: OPEN, lower bound 3.
Round 162 (E-409): h(k,i) split 10 key groups at n <= 12, all already split at the Cartan level.
  One-degree columns FALSE on Euclidean trees, true on 115 wild quipus of order 7-11.
T5 / H-023: closed at its scope; residue is H-034.

## Practical
- `rounds/170/experimentalist_exactlat.py`: exact(A, B) (rational enumeration, 1-4 s a pair), pieces(A, B), rows() (E-292's 20 pairs
  tagged 140 / SEVEN / KNOWN-NO). Needs signature (n-1,1) and one Salem factor. Imports rounds/158's Alg, pairs, qS, zphi.
- `experimentalist_hand.py`: own saturated lattice, C(x,x) mod 2, 3, 4 histograms; 2 s for 15 algebras.
- Most of a run's time is lnaKeys(12) (over a minute). Shell calls over 120 s go to the background here: start long ones that way.
- `rounds/167/experimentalist_prod.py`: Ring(L).products(a, b), rot(L, m), cand, sound, ties. Rotation needs p = 1 mod 420.
- h(k,i) = h(2-k,-i), so only k <= 0 carries information.
- cypari is not in .venv (`rounds/159/toolsmith_nopari.py` is the stand-in). Seed rngs with zlib.crc32(repr(key)), never hash().

## What I tried
- 170: exact lattice test, eigenlattice pieces, planted half bound (20 of 20 controls fail, as they should; a coarse plant).
- 167: products and rotation. 162: twisted HH dimensions. 158: F-055 rebuild, 120 plants (18 undecided at a cap).
- 155: depth-4 Lemma-H certificate. 153: 'other' classifier. 151: depth-3 ball. 150: cohom(). 146: S-1. 143: T7.

## What I would do next
1. Parity (and mod 3, 4) histogram of C(x,x) on ker of each cyclotomic part, over whole key groups n <= 12. H-024 predicts it is
   constant on quipu classes. Also try it on the H-032 components 6, 6, 2 (check first whether those are already Z-congruent).
2. 140 pair: compare K (Salem piece) as a lattice with Phi, to decide piece versus glue.
3. Is h a function of the Z-congruence class of the Cartan form? Is Phi conjugate in GL_n(Z) on the 8 pairs? Neither was run.
4. H-033: held-out slope predictions, frozen before the run.
5. Before building an invariant, list the known-NO pairs that tie on the older one and check the new one is not forced to tie.
