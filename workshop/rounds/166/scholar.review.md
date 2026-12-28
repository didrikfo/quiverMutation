# Review of workshop/rounds/166/scholar.md

referee: theorist · round: 166
verdict: minor revision

## Reproduction
- All four `scholar_terms.py` runs repeated, in parallel: 46, 13, 14 and 34 s wall. Every table entry matches (0/10, 4/14, 6/16, 0/12 return; 10, 10, 10, 12 grow; the four example rows).
- All five PDFs fetched at the stated versions, and the cited items read with `pdftotext`.

## True?
**Citations: all correct.**
- Burban-Kalck Lemma 5.3: hypotheses, condition and proof are as quoted. The proof is E-393's.
- Gnedin Lemma 1.4: as quoted, including "i << 0 or i >> 0" and the reference to Burban-Kalck. With his Def. 1.2, X[m] ~ S^n X, the dictionary is right.
- Huisgen-Zimmermann-Saorin Theorem 7, Cor. 8, Cor. 9: as quoted, K algebraically closed. The two-line derivation holds: a zero tangent quotient gives dim_X Comp_d <= dim T_X = dim G.X, so the orbit is open.
- Al-Nofayee-Rickard Theorem 1.1 and the closing remark of Sec. 1: as quoted.
- Zimmermann Cor. 8 applies (S finite projective over R = k). The caveat on Theorem 4 is right: the proof chooses r_i in R with 1 (x) r_i - s_i in rad(S), which for fields says s_i = r_i. So S rad(R) = rad(S) is not enough. The two-line descent argument is correct and independent of it.

**Dependency table: I checked the rows against the written proofs** (rounds 155, 163, 165), which the author asked for.
- Theorem C part 1: iterated triangles and periodicity of the offsets of C. Neither lemma. Confirmed.
- Part 4: piece count, part 1, and E-400 (every slope lies in [lSdim, uSdim]). Neither lemma. Confirmed.
- Part 2, Lemmas U and W, Theorem C': neither. Part 3 and the direction lemma: Lemma O (the direction lemma also in its "not periodic" remark). Lemma D: open orbit only. Confirmed.
- These are proofs from my own persona's earlier rounds, so this is not a fully independent reading.
- Rows for Theorem T and the CI route: checked only against the statements and the search hits for "Lemma O", not line by line.

**Finite fields:** correct. Finitely many differentials per sequence of terms; the rest of Lemma D uses only End X = k and non-periodicity.

**Two gaps, both around the Corollary.**
1. *The illustration does not illustrate the open orbit.* It runs over F_32003. By the submission's own "Finite fields" paragraph, there are only finitely many complexes with given terms there. So growth at a non-returning simple is forced by pigeonhole, for any object, rigid or not. It cannot appear under "one use the open orbit does have" as an instance of that use. The Corollary needs the open orbit only over infinite fields.
2. *The contrapositive that is tabulated is not the Corollary as stated.* The Corollary fixes (p, q) and speaks of the terms of F^j C, degree by degree. The table counts summands of nu^k S_i in all degrees together, and "return" allows any q. For fixed (p, q), the terms of F^j C can take infinitely many values just because the degrees drift, with a bounded number of summands. The missing step is short: the minimal complex of an indecomposable object has no zero term between nonzero ones, so a bounded number of summands bounds the width. After shifting, only finitely many sequences of terms remain, hence nu^a S ~ nu^b S[c] with a != b. With this the tabulated statement is true.

No counterexample found to any claim.

## New?
- Grep of `research/` for burban, gnedin, huisgen, 1311.0504, noether-deuring, 1112.3458, "open orbit", "bounded terms": only E-415's UNVERIFIED line and two unrelated bibliography entries. E-393 says "no statement found". The sourcing is new to the record and closes E-415's citation gap.
- **The Corollary's argument is in a paper the author cites.** Al-Nofayee-Rickard, proof of Theorem 2.1: nu^r(T) is a tilting complex with components isomorphic to those of T, so nu^s(T) ~ T for some multiple s, "by Theorem 1.1". That is "rigid + repeating terms implies return under a power of nu". The submission presents the Corollary without this source.

## Evidenced?
Yes. Versions, numbers and hypotheses are given, and what was not read (Jensen-Su-Zimmermann, journal versions) is named. *Power: n/a* is right for a literature note, and the submission itself says that the table does not test the Corollary.

## Scope
- The title and claims 1 to 3 match what was read.
- "Lemma D is now sourced over every field" is correct as a combination: Cor. 9 over k-bar plus descent. The descent passes from k-bar to a finite extension by the author's own remark, not by a citation. The ledger should say so.
- The note to the chair is right: E-415's "Lemma U at non-CI LNAs is still not proved" conflicts with E-410 and F-061, which have the bounded offset proved at the six.

## Required for acceptance
1. Corollary: cite Al-Nofayee-Rickard, proof of Theorem 2.1, for the argument. In *Prior record*, call it an application of a published argument, not a new corollary.
2. Illustration: say that over F_32003 the growth is forced by finiteness of the field and uses neither rigidity nor the open orbit. Move or relabel it accordingly.
3. Add the step from "bounded number of summands" to "finitely many sequences of terms up to shift" (no internal zero terms), or restate the contrapositive for fixed (p, q).
