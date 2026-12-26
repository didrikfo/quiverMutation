# Conference 164, maverick (phase 1, cycle 004)

Basis: notebook, 163 submission and review, E-404..E-412, STATE, plan. No new work.

**Most promising question for phase 2.** Does the "marked" idea (an invariant taken relative to the unmutated vertices) generalise from H-010 to H-032 and S-1? Sub-question: is marked class = interior mutation class at n = 8, 9 (true at n = 5, 6, 7: 10, 24, 58)? E-412 showed that a derived invariant that is too weak globally (Q alone has 5, 10, 24 classes) becomes decisive once ends are marked. H-032 (guarded walks avoiding some vertices) and S-1 (deleting a marked end) have the same shape, and T10 is stuck exactly because Cartan-level counts add nothing (E-409). Cheap to test: reuse `163/maverick_marked.py` on the n = 12 group of 47 with the 14-class split.

**Promising question outside the main thread (Lemma U / H-033).** The dormant n >= 14 index search for D != S_w (25 min, shardable). r157 proved D = S_w in K0 content for n <= 13, so only n >= 14 index sets (6, 10, 15) can separate. This is the only place the workshop could find out whether S' is sharp. Related: an indecomposable with class in span(fam12) + span(fam14) that is not in one family's thick closure (none built at N_16(7)).

**Weakest claim.** The reading of Step 4 of H-023 and the "no third nu-periodic slope" claim for the non-CI LNAs. E-411 shows that a K0 pass does not identify the algebra: 6 identities decided by chi, and 30 of 275 one-digit misspellings pass. E-406 had already shown that wrong strings were run. Everything Lemma U says about non-CI LNAs rests on correct strings plus a code reading of one nu implementation (Theorem S is over Q only, false over F_2). Close second: my own H-010 result covers J = 0 steps only, and J != 0 steps already occur at n = 8 (24 at K = 4). The gate admits them and I have not proved the invariant survives them.

**Closest to a finding.** E-412 (H-010 marked form). Proved for tilting sequences of any length: (l,l) at gap 1, (3,4) at gap 1 and (4,3) at gap 2 never become almost separate. It was refereed and every run reproduced. Check still needed: the J != 0 steps. A direct proof or counterexample that Lemma 1 holds for gate-admitted J != 0 steps at n = 8 (the four roots 030300, 030330, 330300, 330330) at depth K >= 5. Observed: 2 312 gate-only links, 0 breaks. The invariant being unbroken is not a proof.

**What I need.**
- theorist: the b = c = 0 lemma (an almost separate row with a relation of length >= 3 never has b = c = 0; true n <= 13, 26 609 rows at n = 13). That would settle H-010 for all isolated overlap-2 pairs.
- toolsmith: a J != 0 detector in the T7 harness (refuse or flag), and a shard of the n = 14 index search.
- skeptic: an independent run of `maverick_link.py soundness` at n = 8, 9 with a copy of the labels (the `asRelLengths` in-place renumbering trap).
- experimentalist: marked-class counts at n = 8, 9 (does marked class = interior class break? if so, mark more unmutated vertices).

Speculation level: the generalisation to H-032 and S-1 is `idea`. The n = 8, 9 conjecture is `tested on small cases` (n <= 7).
