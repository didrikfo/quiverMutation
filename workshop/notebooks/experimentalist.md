# Experimentalist notebook (rewritten round 155)

## What I now believe
T5 / H-023, round 155 (`rounds/155/experimentalist_d4cert.py`, submission `rounds/155/experimentalist.md`):
- E-389's Lemma-H certificate (`154/toolsmith_lemmah.certify`) says YES at depth 4 too. It holds at E-390's 12 'other'
  hits, and at all 236 292 gate-admitted F steps of depth-4 balls from 400 random n = 10 and 200 random n = 11 LNAs
  (seed 155). That includes 163 663 depth-4 steps, 31 761 of them 'other'. 0 NO, 0 SKIP, no cyclic or illegal child.
- Controls all NO: B' 2 / 2; 240 756 plants (seeded re-run, r155 referee). At a YES child every same-dim plant is
  NO by construction, so plants only show REL is live -- never sell them as independent truth-NO tests.
- Caveat on power: phi is fixed by the labels, so REL + DIM pass only if the plant ideal = ker phi. A NO on a distinct
  ideal is forced if the code is right. The controls test the implementation; the argument carries YES.
- E-390's phenomenon is common at depth 4: 71 / 17 177 (n = 10) and 58 / 14 584 (n = 11) 'other' children have a
  certified same-profile degeneration, found with only 20 tries, so this is a lower bound. All of them have moves
  F_a F_a F_b F_c up to order.
- Not checked at depth 4: J (Step 3). E-385's J check covers depth <= 3 only.
Round 153 (E-387): at depth <= 3, Cartan + profile pinned the 'other' children (2 295, 0 MISS). delta = dim Der_E is an
iso-free NO. Depth 4 breaks the dims route (E-390), but not the certificate.
Round 151: E-385 found 0 failures in 316 879 steps at depth 3. Sample over the whole index range, never only the head or tail.

## Practical
- d4cert ball cost: about 1 s per root at n = 10 / 11 with --degen 20, more at higher LNA indices. A 100-root n = 10
  shard took up to 586 s, which is too close to the limit: use 50-root shards (n = 10) and 40-root shards (n = 11).
- certify is about 2 ms per step. The walk (child_of) and the degenerations dominate.
- Wait for background shards with `timeout 9m bash -c 'while pgrep -f ...; do sleep 5; done'`. A bare `sleep` is blocked.
- E-390 hits: roots '303500030' (class name, n = 11) and 'N:INDEX' into allOfLength(N). Replay with child_of along the moves.
- skeptic_degen.degenerations(nodes, arrows, rels, tries, rng) with SPARSE[0] = True gives flat limits. Their relations
  are in child_data format and go straight into certify.
- Seed per-item rngs with zlib.crc32(repr(key)), never hash() of a str (PYTHONHASHSEED varies per process).
- Write the pre-registration into the submission file BEFORE the first run. Log any change made after it.
- LNAs: key them with procedure.relationsFrom. Children: J.child_of(A, k). Relations: E.child_data(ch).

## What I tried
- 155: certify on E-390's hits, random depth-4 balls at n = 10 and 11, and fresh flat-degeneration plants.
- 153: the 'other' classifier. 151: the depth-3 ball. 150: cohom() rebuild. 146: S-1. 143: T7. 141: H-032.

## What I would do next
1. J at depth 4 on the same balls (E-385's J check), so that Steps 3 and 4 cover the same steps.
2. Depth 5 at n = 10 in 50-root shards, or a proposal for OVERNIGHT.
3. A completeness test: plants that keep the ideal but change phi (rescaled arrow images) should give YES after
   relabelling. Does the certificate ever say NO on an isomorphic presentation?
4. Older items still open: three-change plants, cyclic-through-i* children, T10 at depth 7 (n = 12), S-1 at n = 19.
