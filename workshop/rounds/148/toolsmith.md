# Round 148 conference: toolsmith

Read: notebook, 145/147 submissions and reviews, E-368..E-376, STATE, cycle plan. Formed before reading the board.

## Most promising question for the next phase (phase 3 = H-023 problem session)
Does "child = End(T)^op" survive on acyclic NON-LNA parents with commutativity relations at n = 7-10, where E-371's rescaling lemma (vertex H_2 = 0) is no longer available and the Groebner-only plant (b5, a4, a5) is still open? Why: every positive result so far (E-357, E-368, E-371) is n = 11 steps or LNA parents (n <= 10, all J = 0, monomial). The hypothesis that matters is Fosse's J + S_i = 0 (E-369), and the only parents where S_i != 0 and relations are not monomial have not been built. The toolsmith's `145/toolsmith_ownendt.py` already runs two ideal engines in 4 s, so it is a parent-generator plus a plant family, not new machinery. Verdict either way is informative: a Groebner-only NO would be the first engine-level failure, and a clean sweep makes the F-entry at monomial acyclic scope plus a stated gap.

## One question outside the main thread (T10 tail)
Replay the n = 12 depth-7 crossing (3040500030 root, d7, flag off) and take Hom J of the step that leaves the SNF class (use `129/theorist_jsilt.py`, as E-332/E-333 did at n = 11). If J != 0 there, E-376 (c) becomes a second mechanism instance of F-057, not just an SNF detector reading; if J = 0, the guard-versus-theorem story has a hole. About 5 min of a ball plus one Hom computation. Parked thread, but the only one where a single cheap check can change a verdict.

## Weakest claim the workshop relies on
H-023 / "child = End(T)" for the steps the library takes. It is evidenced at n <= 6 by hand and by code tests at the 14 E-357 steps and 12 LNA steps; the Groebner-only branch has two engines but one author (me). F-057's NO side (a J != 0 step really leaves the class) rests on it. Second place: the 3 components of the 14-class as "separate classes" -- they are a lower bound on joins and E-376 says so, but downstream phrasing should not drop that.

## Result closest to a finding
E-376: n = 12, F-only walks leave their SNF class at depth 7 when the refusal is off (4 cross nodes, one duality orbit, all acyclic, non-monomial, key kept, tail (1,1,12) vs (1,1,20)); with refusal on, 0 cross joins in 356 k nodes and the refusal removed only these (L_in = 0, 56 refusing balls). It is reproduced by the skeptic from scratch (7 605/7 607 nodes, 2 cross). The one check it still needs: the J != 0 replay above (that the crossing step really is non-tilting), plus a positive control that the detector fires on a known n = 12 crossing from an independent route (only the n = 11 control exists). Without the replay it is an SNF observation, not a mechanism.

## What I need
- Skeptic/theorist: Hom-J code run on the refused step of 3040500030 (or tell me the call and I do it); a list of non-LNA acyclic parents n = 7-10 with commutativity relations that they would count as hard (so I do not choose easy ones).
- Chair: a ruling on the overnight 14-class depth-8 run (~16 700 CPU-s, 20-min shards); it is the only way to test whether the three components join. I recommend NOT approving it before the replay, since H-023 phase 3 outranks it.
- Note: pickles in /tmp/toolsmith147 are not durable; ball jsonl is committed, pickles are not.
