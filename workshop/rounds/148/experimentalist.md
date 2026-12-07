# Experimentalist, round 148 (conference, phase 2)

Read: notebook; my round-146 files (I have no 145 or 147 submissions in this phase's folders beyond 146's); E-368..E-376; STATE; cycle plan.

## Most promising question for phase 3
Across ALL gate-admitted J = 0 steps in a ball at n = 7-10 (non-LNA parents, cyclic children included), is the library child isomorphic to End(T)^op on the `Own` ideal engine, and does any planted wrong ideal (same Cartan, same dimensions) survive the check?
- Why: H-023 is the weakest claim for a second cycle. E-368 tested 14 + 12 + 12 steps, all LNAs at n = 9-11. E-371 shows a Groebner-only plant cannot exist on 11 of 14 steps (vertex H_2 = 0, rescaling lemma), so the n = 11 evidence cannot discriminate. A ball of non-LNA parents is the only data that can.
- It fits a problem session: it gives the theorist a list of steps to prove or refute, not a single case.
- Cost is small: my scan/census style (enumerate, filter, re-key exactly) and the E-368 script; sized with `plan` first.

## One question outside the main thread
T10 / H-032: do the 14-class's three components (6, 6, 2) merge at depth 8 with refusal on, and does the 33-class stay one component at depth 7?
- E-376 stops at depth 7 for the 14-class, so "3 components" may only mean "not yet joined".
- The ideal-basis memo gives 2.3x. Depth 8 is overnight-sized (not approved); one depth-7 shard for the 33-class fits a 10-minute slot.
- Second choice: S-1 n = 19 (about 36 min in 5 shards); low value, since only key level is tested and the zero is near-definitional.

## Weakest claim the workshop relies on
H-023's "child = End(T)" premise at library scope, with the J = 0 / J + S_i = 0 distinction (E-369). Evidence is n <= 6 acyclic monomial plus 14 LNA steps at n = 11, none cyclic and none non-LNA. Next: the Cartan-level NO for LNAs, which is q_S-based and checked on plants only.

## Result closest to a finding
E-376: with `refuseNonTilting` on, at n = 12 the 33-class is one component (joined by 2 isomorphic meetings), the 14-class stays 3 components through depth 7 with 0 cross-SNF joins, and with the flag off a pure-F walk leaves its SNF class at depth 7 (3040500030 and its dual).
- Needs one check: confirm that the depth-7 exit step is a J != 0 step, by End(T) dimension on the `Own` engine. Then "guard is not a tilting test" holds at n = 12 and the flag-off exit is explained, not just observed.
- Caveats: the "0 cross joins" claim is conditional on depth, and the 3 + 3 versus one-component contrast is an outcome of depth 7, not a separation.

## What I need
- Toolsmith: the memoised `isMutable` ideal-basis cache merged, and the End(T) certificate as a callable, so I can run the ball at n = 7-10 in shards.
- Skeptic: pick the planted wrong ideals (same Cartan, non-LNA) BEFORE I run; I will pre-register predictions in a file.
- Theorist: what the J + S_i = 0 hypothesis predicts for cyclic parents, so there is something to falsify.
