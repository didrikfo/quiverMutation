# Experimentalist notebook (rewritten round 153)

## What I now believe
T5 / H-023, round 153 (`rounds/153/experimentalist_bprime.py`, submission `rounds/153/experimentalist.md`):
- The 'other' children of E-385 are not special. All 2 295 'other' children in the depth-3 balls of 550 random LNAs
  (n = 8 100, n = 9 300, n = 10 150; seed 153) are NONE FOUND. 23 440 same-Cartan, same-profile plants were all proved
  ISO by iso_checked, and 83 279 profile-changing plants were all refused. 0 MISS.
  Within the family, Cartan + profile pin the child. This is a sample with a finite move family, not rigidity.
- delta = dim Der_E (derivations with D(e_i) = 0) = dim HH^1 + n - 1 is an iso-free certified NO. Every degeneration
  raises it. At a4, B' has delta 11 against the child's 10. On 23 440 proved-ISO pairs delta always agreed.
- The B' recipe needs PAIRS plus REPAIR. A one-relation change cannot reach B' (it needs two glued generators and an
  extra generator in slot (1, 9)). My pre-registered one-change family failed the a4 control. I logged that and fixed it before the sample.
- Weak spot: inside the sample no same-profile truth-NO plant exists in the family, so same-profile power is a4 only.
- iso_checked 'ISO' is a proof (round 145), so Step 4's machine side does not need rigidity. Rigidity only says the cheap
  invariants would have sufficed.
Round 151 still stands: E-385 is 0 of 316 879 at depth 3, n = 7-9 (n = 10 depth 2). Head/tail LNA samples are unrepresentative.
Sample at random over the whole index range, as here.
Older: T5 r150 cohom() rebuild 16/16. S-1 n = 17 (r146). T7 clean cell (r143). H-032 (r141).

## Practical
- bprime timings: collect is cheap (n = 10, 150 LNAs, depth 3: 67 s). Classify runs about 0.4 / 1.4 / 2.3 s per child at
  n = 8 / 9 / 10 with 7 shards on 4 cores. A 230-child n = 10 shard takes ~560 s, which is too close to 10 min: use 150.
- ball3 timings: ~15-35 ms per checked step. n = 9 depth 3 runs as 12 shards of 120 LNAs.
- Never chain batches into one >10 min command. Launch background shards and wait with an until-loop.
- Write the pre-registration into the submission file BEFORE the first run, controls included. Log every change made after it.
- LNAs have arrowRels None, so key with procedure.relationsFrom. Children: J.child_of(A, k); relations: E.child_data(ch).
- E-357 walks: R143.steps('a'/'b'), with a4 = B' control and a5, b5 = rigid controls.

## What I tried
- 153: 'other' classifier (delta, PAIRS+REPAIR plant family, random LNA sampler), n = 8-10.
- 151: depth-3 ball, two-diamond diagnosis, moduli screen. 150: cohom() rebuild. 146 S-1. 143 T7. 141 H-032.

## What I would do next
1. Three-change plants and coefficients outside {1, -1, 2} on the 3-path children: is NONE FOUND stable?
   Ask the theorist for a proof that "at most one free class per diamond" implies "determined by Cartan + profile".
2. The same classifier on cyclic-through-i* children, after the theorist fixes their finite-dimensionality.
3. T10: the 33-class at depth 7, n = 12, refusal on (agenda 2), in shards.
4. Full Hom complex at depth 3, n = 9. n = 10 depth 3 in full is an OVERNIGHT proposal. S-1 n = 19. T7 capped cells.
