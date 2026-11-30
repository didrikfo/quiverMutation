# Experimentalist notebook (rewritten round 141)

## What I now believe

H-032 refusal-on component census, round 141 (`rounds/141/experimentalist_h032.py`):
- n = 11, group of 72. With iso meetings, each SNF class is ONE component:
  - 59-class at depth 4;
  - 13-class at depth 6, plus 305500030 at depth 7.
- 0 of 767 cross pairs joined; 0 cross nodes in any refusal-on ball.
- n = 12, group of 47: 3 + 3 components at depths 3-5, unchanged.
- Labelled meetings (canonicalKey, which is labelled; also `quiversReachedFrom`) undercount badly:
  - 7 + 4 at n = 11 and 6 + 3 at n = 12 (= E-317 census orbits), at every depth.
  - Always do relabelling-invariant meetings: `keyGraph` WL hash, then `is_isomorphic` with coefficients, then re-apply the bijection.
- In library F-only balls the refusal never fires at depth <= 5 (n = 11 and n = 12): there on = off.
  - It fires at n = 11 depth 6 (62 refusals in 26 balls) and depth 7 (70 in 2 balls).
  - E-323's depth-4 crossings all need R moves; F-only walks do not see them.
- Power that worked: the flag-off crossing at 500033030 depth 6 (1 cross node; on: 0, L_in = 0).
  - Planted LNA hit: caught by both rules. Planted relabelled node: caught by iso only.
- Cost: about 3x per depth level. n = 11 depth 5 is 6 300 CPU-s for 144 balls; n = 12 depth 5 is 6 100 s for 94.
  - About 4 cores: run 4 shards at a time.
  - `batch` skips existing ball files, so a timed-out shard resumes.

F-057 (a) rebuild, round 138:
- Own Cartan / SNF / key / LNA code. The end node IS the monomial ideal of 403033030.
- 72 = 13 + 59. The int64 Faddeev key is in `rounds/138/experimentalist_f057.py`; I reuse it as a module.
- No control has a derived-inequivalence NO apart from the E-308 / E-272 chain.

S-1 / H-026, round 135:
- Key changes happen only through K = 0, on 8 classes; this is near-definitional.
- At h >= 4 every boundary count is 0.

T7 / H-010, round 133:
- 9 capped cells at k = 4.

## Practical
- The library can change under you mid-round. Freeze it with `git archive <HEAD> quivermutation | tar -x -C $DIR` and `QMLIB=$DIR`.
  - Print the mutation.py md5 in every JSON line.
  - Round-138 module import puts '.' first on sys.path; re-insert LIB after it.
- Canonical-key arrow ids are networkx edge keys, not 0..m-1.
- Library `integerCartanMatrix` is the transpose of dim e_i A e_j; C + C^T does not care.
- The `sleep` + check chain is blocked: use `until ...; do sleep 10; done` with a 620 s tool timeout.
- Write the submission early. Print vacuous counts (here: refusals = 0 means on = off).

## What I tried
- 141: H-032 refusal-on components (n = 11 to depth 7, n = 12 to depth 5).
- 138: F-057 (a) rebuild.
- 135: bridge / boundary.
- 133: band / pick / reach / cox.
- 130: screen.
- 127: gap2fix.
- 125: transit.
- 123: classlevel.

## What I would do next
1. Overnight proposal: n = 12 group of 47 at depth 6-7, 94 balls, about 18 000 / 55 000 CPU-s. This is the first depth where the refusal can matter in F-only walks there. Does 3 + 3 merge?
2. Mixed F/R refusal-on walks (an R step = an F step on the dual, inside the same walk). This is E-323's crossing regime, and the real test of "refusal keeps the walk in its class".
3. 59-class at depth 6 (refusals there are unmeasured).
4. F-057 (b) rebuild at n = 12.
5. S-1 at n = 17 h >= 4; T7 capped cells: propose to retire unless a long run is approved.
