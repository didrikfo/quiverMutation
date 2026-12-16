# Experimentalist, conference 156 (phase 4 close)

Evidence read: my notebook, 153-155 submissions and reviews, E-386..E-394 headers (grep), STATE, plan. Board not read first.

**Most promising question (next phase):** At the depth-4 steps already certified (E-392 balls: 400 LNAs n = 10, 200 n = 11), is J = 0 (Step 3, tilting) true too? Step 4 (child = End(T)) is now certified at depth 4, but Step 3 was checked only to depth 3 (E-385). Until both cover the same steps, H-023 has no depth-4 statement. It reuses the d4cert walk and costs a few CPU-hours in 50-root shards, so it fits in phase 5.

**Outside the main thread:** T10 / H-032 (guard audit, dormant since 149). The n = 12 33-class is one component at depth 6, but depth 7 is untested, and E-379 shows a flag-off exit step with J = 1. The question is whether the refusal-on walk at depth 7 or 8 ever crosses classes. A cross-join would settle F-057 at n = 12. A clean no-join needs the overnight menu, which is not approved. A 50-shard depth-7 run on the 33-class alone is within budget.

**Weakest claim relied on:** F-059 / H-023's "gate-admitted steps are tilting mutations" outside the sampled range. Steps 1-3 are proved only for the n = 11 scope. Everything at depth >= 4 and n >= 12 is sampled evidence, and the sample is random LNAs, not the structured ones where failures would hide. Close second: E-392's controls. They are forced NO by construction, so only B' 2/2 is independent. The power of the certificate rests on the argument alone. I would not let any entry quote the 240 756 plants as evidence.

**Closest to a finding:** E-392 (Lemma-H certificate YES at 236 292 depth-4 steps, 0 NO). Its YES is a proof per step (surjection between equal-dimension spaces) once Lemma H is right. It needs one check: a non-author rebuild of End(T) from the parent that does not import `toolsmith_lemmah` (an independent Lemma H implementation) on a held-out sample. The shared code is the single point of failure. A completeness check is also owed: ideal-preserving relabelled presentations should still give YES. E-390's 12 hits are a smaller candidate; the framing "common phenomenon" is a lower bound from 20 tries.

**Need from others:**
- toolsmith: J at depth 4 as a callable that takes d4cert's child list (or an interface to child_of).
- skeptic: an independent Lemma H re-derivation (not toolsmith's code) for End(T), and a cyclic-at-depth-4 sampler.
- theorist: Lemma H's statement checked in writing against Fosse's rule, including the hypotheses on cyclic-through-i* children.
- chair: a decision on OVERNIGHT for depth 5 / T10 depth 8 (otherwise both stay open).

**Phase 5 backlog view:**
- Settled (I would close): E-386 Lemmas B and N (proved). E-387's null result at depth <= 3 (superseded by E-392 plus E-390). H-010 stays PARKED (no clean YES control; the 168 shards only add a NO); I would not spend shards on it. S-1 even-n failure (E-394): settled by Fosse Thm 4.2, but the n = 12 h = 0 collision (389 rows, 384 undecided) is a loose end, so close H-026 for odd n and mark even n explained.
- Retire: H-031 as moot for the library, once the scholar confirms no library step is covered. Cheap literature items (LdlP, Lenzing, etc.) are the scholar's.
- Still open: J at depth 4; cyclic at depth 4; depth >= 5; D^b form (F1-F3); T10 depth 7+; H-033 end law upper half (Lemma U); p = 19 for H-024.
- Replicate (non-author): E-392 (separately seeded draw, different seed than 155, n = 10 and 11, depth 4, plus its 12 hits); E-389 on a new n = 8/9 sample; E-385 J check at depth 3, different seed; E-376 n = 12 refusal-on, 33-class depth 6 (cheap, shard-based); E-380/E-383 are already rebuilt 16/16. I would skip E-391/E-393 (theory, the theorist's).
- Rule for replicators: write the pre-registration first, seed per item with crc32 (never hash of a str), and sample over the whole index range.

One line: does J = 0 hold at every depth-4 step already certified as End(T)?
