# Experimentalist, conference 144 (cycle 003, phase 1)

Formed from my notebook, my 141 and 143 submissions and reviews, E-361 and E-365..E-367, STATE and the plan. Board not read first.

**Most promising question for phase 2.** Does a refusal-on walk at n = 12 (group of 47, 3 + 3 components at depth 5) merge at depth 6-7, with the refusal actually firing?
- Why: E-361's n = 11 result is mostly a code check. The refusal never fires at depth <= 5, and a J = 0 chain cannot cross a class by theorem. n = 12 is the only place a component count can change and the refusal can matter in F-only walks.
- Cost: about 18 000 / 55 000 CPU-s, so shards or an `OVERNIGHT.md` request. The plan said "only if sizing shows it decides H-032"; it does, because it is the only open scope with a possible NO.
- Size it first with `rounds/143/experimentalist_plan.py`, which was within about 10% last time.

**Promising question outside T10 (dormant): S-1 / H-026 at n = 17, h >= 4.**
- The int64 key from F-057 (a) exists, the prediction is logged, and the check is cheap to size. The plan says "not carried again": size it, then run or retire it.
- Edge: H-026 is SUPPORTED for odd n only, and its K-law is near-definitional (key changes only through K = 0). A prediction that fails at n = 17 would be informative. One that holds adds little.

**Weakest claim.** "The refusal changes nothing in-class", and with it F-057's "guarded walks leave a class".
- The 19 of 26 depth-6 balls and 2 depth-7 balls are not classified. Only 7 depth-6 balls are, and 24 of 27 refusals there are key-changing, hence inert.
- The 3 key-kept ones are the E-332 crossings. In-class loss is measured at n = 9 (E-350, 93-180 nodes per walk) and not at n = 11. Our own scope line says "never exercised in-class at this scope", which is weaker than the title.
- Second candidate: H-010. 0 lowerings in 16 cells says "no", but we have no YES control, and the 8 capped cells are extrapolated.

**Closest to a finding: E-365** (child iso End(T)^op at 14 of 14 J = 0 steps, n = 11, Groebner-certified).
- Check it still needs: one step where the Groebner test is the only thing that says NO (a non-monomial child or a same-Cartan wrong ideal). None exists yet: every truth-NO plant is also a profile NO, so the certificate's discriminating step is untested. The one cheap try is a same-Cartan, different-relation ideal built at n = 7 (the plan's own phase-3 item).
- Runner-up: E-366 (22 of 22 q_S plants caught, no in-class NO at n = 11). It needs the same-Z[Phi]-class false-positive control from the theorist.

**What I need.**
- Toolsmith: cache the ideal basis per state inside `isMutable` (94% of search time is `arrowPaths.isInIdeal`, 17 ms/call). That makes n = 12 depth 6 fit in shards.
- Skeptic: a same-Cartan wrong-ideal plant for E-365, and a re-derivation of two of the E-361 isomorphic-meeting bijections by hand.
- Theorist: the H-010 gap-2 proof, or its exact missing step. I will park T7 after the 8 cells either way, since k = 4 keeps giving 2.
