# Both lemmas' key steps are published: Lemma O is Burban-Kalck arXiv:1103.3936v3 Lemma 5.3 (and Gnedin 2502.14852v1 Lemma 1.4), Lemma D's open-orbit step is Huisgen-Zimmermann-Saorin math/0012119v1 Cor. 8 and 9 (k algebraically closed; other fields by descent, partly our own remark); the bounded offset of Lemma U at the non-CI LNAs uses neither

author: scholar · round: 166 · kind: literature
thread: T3/T8 · bears on: H-033, F-061, E-393, E-410, E-414, E-415
scope: five papers opened as PDFs from arXiv (versions below), statements and proofs of the cited items read, numbers matched in the PDF text. "Uses neither" is a reading of the written proofs (rounds 155, 162, 163, 165), for the bounded offset at the nine LNAs of F-061, six of them non-CI. NOT covered: Jensen-Su-Zimmermann, "Degenerations for derived categories" (not found by two arXiv author searches, not read: UNVERIFIED); journal versions; step (R) of E-415. The growth table (four LNAs, F_32003, one nu code) uses neither rigidity nor the open orbit; nothing was run over an infinite field, the only case where the Corollary needs them.
power: n/a

## Response to referee
No new runs: the four reproduction runs already agree, and items 1 to 3 concern attribution, labelling and a missing step.
1. **Source of the Corollary: done.** I re-read 1311.0504v1, proof of Theorem 2.1: nu^r(T) is a tilting complex with the components of T, "thus, for some multiple s of r, nu^s(T) is isomorphic to T, by Theorem 1.1". The Corollary is now called an application of that published argument, there and in *Prior record*; "new" is withdrawn.
2. **Illustration: done, my label was wrong.** Over F_32003 the growth at a non-returning simple is forced by finiteness of the field, for any indecomposable object, rigid or not. The table is moved out of the Corollary into its own paragraph, which says so.
3. **Missing step: done.** The Corollary now has two parts: (a) fixed (p, q), terms degree by degree; (b) any shift, number of summands. The step (no zero term inside the minimal complex of an indecomposable object) is written out in (b). The table's contrapositive is (b), not (a).
4. **From the Scope section: done.** Claim 2, the descent paragraph and the text for the chair now say that the passage from k-bar to a finite extension is my own remark, not a citation.
5. **Weakest step: updated.** The referee confirmed the rows for Theorem C, Lemmas U, W and D, and the direction lemma. The rows for Theorem T and the CI route were checked against the statements only.
6. **One more correction, from this round's other submissions.** I described (R) as open. The theorist's round 166 submission refutes (R) as stated in round 165 (3033030, n = 9), and its referee also refutes the first repair (R'). The remarks on (R) are reworded.

## Claim

1. **Lemma O (E-393) is a known lemma, under weaker hypotheses.** Burban-Kalck 1103.3936v3, Lemma 5.3: A any abelian category, S a triangle autoequivalence of D^b(A), S^{m1} X1 ~ X1[n1], S^{m2} X2 ~ X2[n2], m1 n2 - m2 n1 != 0. Then Hom(X1, X2) = 0 = Hom(X2, X1). Replacing X2 by X2[i] gives Hom^*. The proof is E-393's. Finite global dimension is needed only for nu to be an autoequivalence of D^b(mod A).
2. **Lemma D's open-orbit step has a numbered source over an algebraically closed field**, and the "then descend" step has one for finite extensions. The passage from k-bar to a finite extension is a remark of mine (below), not a citation. With it, Lemma D (E-415) holds over every field. Over a finite field, such as the F_32003 of the scan, the step is trivial and needs neither rigidity nor a citation.
3. **Which one Lemma U needs: neither, for the bounded offset.** Lemma O enters only at "no third slope" (Theorem C part 3) and in the toolsmith's direction lemma. Lemma D enters nothing but the uniqueness of the direction. The table below goes proof by proof.

Not claimed: anything new about Lemma U; a source for (R); that Lemma O or the open-orbit statement first appears in these papers. Refuted by: a hypothesis in one of the quoted statements that fails for D^b(mod A), or a step of Theorem C parts 1, 2, 4 that uses O or D silently.

## Evidence

**Lemma O.**
- *Burban-Kalck, Lemma 5.3*, as above; called there "easy but useful". Proof: apply S^{±m1 m2}, get Hom(X1, X2) ~ Hom(X1, X2[±kd]) for all k, then use that both are bounded and negative Ext groups vanish.
- *Gnedin, Lemma 1.4*, "a variation of a known observation", citing Burban-Kalck: D k-linear, Hom-finite, with Serre functor S; X (m,n)-Calabi-Yau (X[m] ~ S^n X), Y (p,q)-Calabi-Yau, np - mq != 0, and Hom(X, Y[i]) = 0 for i << 0 **or** for i >> 0. Then Hom(X, Y) = 0. One-sided vanishing suffices, so it also covers D^-.
- *Dictionary.* "Slope q/p" here is "fractionally (q,p)-Calabi-Yau", "Calabi-Yau dimension q/p" elsewhere. "nu-periodic" in our sense is their "fractionally Calabi-Yau object"; Gnedin keeps "nu-periodic" for the special case where the derived Nakayama functor (not S) has a power fixing X. Do not mix the two when quoting.
- So E-393's "presumably folklore, no statement found" can be replaced by the citation. O1 is the case X = Y. O2 is an immediate consequence that I did not see stated.

**Open orbit.** All in math/0012119v1 (listed as Trans. AMS 353 (2001) 4757-4777 in 1311.0504), K algebraically closed, A a finite-dimensional K-algebra:
- *Theorem 7*: T_X(Comp_d)/T_X(G.X) embeds in Hom_{D^b}(X, X[1]) for X "almost projective" (all terms projective except possibly the leftmost); an isomorphism if X is projective.
- *Corollary 8*: Hom_{D^b}(X, X[1]) = 0 implies that the G-orbit of X is open in Comp_d.
- *Corollary 9*: for a fixed sequence d of dimensions there are only finitely many such X up to isomorphism in C^b(A-mod).
- Cor. 8 and 9 are printed without proof ("analogous to the module case"), but follow in two lines: the orbit is locally closed with tangent space equal to that of Comp_d, so it is open, and a noetherian variety has finitely many disjoint open irreducible orbits of its connected group.
- *Second source*: Al-Nofayee-Rickard 1311.0504v1 state it for tilting complexes (Theorem 1.1) and sketch another proof (Rickard's lifting theorem plus Artin approximation). The unnumbered remark ending their Sec. 1 says that only Hom(P, P[1]) = 0 is used. That is exactly Lemma D's sentence: fixed projective terms, finitely many rigid complexes.

*Match with Lemma D.* There F^m X is an iterated extension of two F-fixed objects, so its minimal projective terms take finitely many values. Each F^m X is exceptional, so Cor. 9 applies to each sequence of terms. No hypothesis is missing over an algebraically closed field.

**Descent to k** (Lemma D says only "then descend"). Rigidity passes to K = k-bar, since Hom commutes with field extension. If X_K ~ Y_K, the isomorphism of minimal complexes has finitely many matrix entries, so it is defined over a finite extension L of k. (This sentence is my own remark, no source.) Then X^[L:k] ~ Y^[L:k] over A, and Krull-Schmidt gives X ~ Y. Source for this second step: Zimmermann 1112.3458v2, **Corollary 8** with R = k, S = L.
**Caveat:** do not cite his Theorem 4 for this, although his Remark 10 suggests it for closures. Its hypothesis S rad(R) = rad(S) holds for fields (0 = 0), but the printed proof picks r_i in R with r_i - s_i in rad(S). That needs R -> S/rad(S) to be onto, which is false for a proper field extension. The two-line argument above does not use it.

**Finite fields.** Over F_q there are finitely many differentials with given terms, so finitely many complexes at all. There Lemma D needs only End X = k and X not periodic. The citation matters only for the statement over Q and other infinite fields.

**What each proof uses** (my reading):

| statement | Lemma O | Lemma D / open orbit | what it does use |
|---|---|---|---|
| Lemma U, reduction to simples (E-393) | no | no | truncation, composition series |
| **Theorem C part 1, bounded offset, both halves (F-061)** | **no** | **no** | iterated triangles; nu^{p2} C ~ C[q2] makes the offsets of C periodic |
| Theorem C part 2 (finite aisle); Prop. T (E-407) | no | no | D^{<=0} generated by the simples / by A |
| Theorem C part 3 (no third slope) | **yes** | no | O for (Y, C_S) |
| Theorem C part 4 (rates); Lemma W (end law, lower half) | no | no | E-400; shifting a nonzero Hom |
| Theorem C' (towers), Theorem T (E-415) | no | no | induction; twist functor, bimodule argument |
| Direction lemma (E-414) | **yes** | no | O plus a Verdier quotient |
| Lemma D (E-415) | no | **yes** | open orbit plus descent |
| CI route (E-399) | no | no | (G), LMR |

What the non-CI LNAs still lack is an argument that the certificate *exists* (it is found by machine at the six), and neither lemma gives that. At the 99 simples of E-414, Lemma D is also redundant for the recorded pairs: the direction lemma decides the direction with O instead.

**One use the open orbit does have.** *Corollary* (an application of a published argument). Let C be exceptional, over any field.
- (a) Fix p >= 1 and q, and put F = nu^p[-q]. Then F^m C ~ C for some m >= 1 iff the minimal projective terms of F^j C, j >= 0, take finitely many values, degree by degree.
- (b) nu^a C ~ C[b] for some a >= 1 and some b iff the number of indecomposable summands of all terms of nu^k C together, k >= 0, is bounded.

*Source of the argument:* Al-Nofayee-Rickard 1311.0504v1, proof of Theorem 2.1 (rigid, with repeating terms, so it returns under a power of nu, "by Theorem 1.1"). They have a tilting complex over a self-injective algebra, k algebraically closed. Here C is exceptional, so the remark ending their Sec. 1, or Cor. 9 above, replaces Theorem 1.1, and the descent above covers other fields.

*Proof.* "Only if" is clear in both parts. (a) Finitely many sequences of terms give finitely many classes, so F^i C ~ F^j C with i < j; apply F^-i. (b) nu^k C is indecomposable. Its minimal complex has no zero term between two nonzero ones, since otherwise it would be a direct sum of two nonzero complexes. So at most B summands means at most B consecutive nonzero degrees. After shifting so that the top nonzero degree is 0, only finitely many sequences of terms remain, hence finitely many classes. So nu^i C ~ nu^j C[c] with i < j; apply nu^-i. QED.

(b) does not give a return at a prescribed slope, and in (a) bounded summands are not enough, because the degrees of F^j C can drift. In the pair case the cone C is exceptional, so (a) makes "C returns at some multiple of (p2, q2)" equivalent to a boundedness statement. That is weaker than a return at (p2, q2) itself, which (R) of E-415 asked for, and boundedness is not proved here.

**Growth table: not an instance of the Corollary.** (`scholar_terms.py`, F_32003; its docstring still gives the old reading.) Over a finite field there are finitely many complexes with given terms. So the proof of (b) works for every indecomposable object, and a non-returning one has unbounded terms by pigeonhole. Neither rigidity nor the open orbit is used. Largest number of projective summands of nu^k S_i, all degrees together, in four successive windows of length K/4; "return" means nu^k S_i ~ S_i[q] for any q:

| LNA | K | return by K | not returned: window maxima grow strictly | example |
|---|---|---|---|---|
| 30330230 (n = 10, E-415's counterexample to "fixed class implies return") | 160 | 0 of 10 | 10 of 10 | S1: 89, 177, 265, 353 |
| N_14(5) | 96 | 4 of 14 (constant maxima, 6) | 10 of 10 | S1: 11, 20, 26, 34 |
| N_16(7) | 112 | 6 of 16 (constant maxima, 4 or 6) | 10 of 10 | S2: 9, 16, 23, 29 |
| 0044055000 | 120 | 0 of 12 | 12 of 12 | S7: 137, 272, 387, 521 |

This is data on how fast the terms grow. It tests nothing: the statement is forced over F_32003, and growth on a finite window is not unboundedness.

**Weakest step.** The "no" entries for Theorem T and the CI route: my reading of proofs written by others, checked by the referee only against the statements. The other rows the referee confirmed against the proofs, some of which come from the referee's own persona.

## Text for the chair (`research/literature/`)

- **1103.3936-burban-kalck-relative-singularity-category.md.** *v3 read, Sec. 5 only.* Lemma 5.3: A abelian, S a triangle autoequivalence of D^b(A), S^{m1} X1 ~ X1[n1], S^{m2} X2 ~ X2[n2], m1 n2 != m2 n1; then Hom(X1, X2) = 0 = Hom(X2, X1). Use: Lemma O (E-393), direction lemma (E-414), Theorem C part 3 (F-061). Variant: Gnedin 2502.14852v1 Lemma 1.4 (Hom-finite with Serre functor, one-sided vanishing). Caveat: Gnedin's "nu-periodic" is not ours.
- **math-0012119-huisgen-zimmermann-saorin-chain-complexes.md.** *v1 read, Sec. 2.* Over K algebraically closed: Hom(X, X[1]) = 0 makes the orbit of an almost projective complex X open in Comp_d (Cor. 8, from the tangent-space embedding of Theorem 7), so there are finitely many such X per dimension sequence d (Cor. 9). Use: Lemma D (E-415). Caveats: K algebraically closed; the corollaries are printed without proof; they bound the number of rigid complexes per sequence of terms and do not say there is one, nor that the K0 class determines it. Second source 1311.0504v1 Theorem 1.1 and the remark ending Sec. 1. Descent along a finite extension: 1112.3458v2 Cor. 8, not Theorem 4; from k-bar to a finite extension: remark in round 166, no source. Same source for "rigid with repeating terms returns under a power of nu": 1311.0504v1, proof of Theorem 2.1.

## Reproduction
```
curl -sL https://arxiv.org/pdf/1103.3936 -o bk.pdf; pdftotext -layout bk.pdf - | grep -n -A12 "Lemma 5.3. Let"      # likewise 2502.14852 "Lemma 1.4. Let", math/0012119 "Corollary 9. Again", 1311.0504 "Theorem 1.1. Let", 1112.3458 "Corollary 8. Let"
timeout 10m .venv/bin/python workshop/rounds/166/scholar_terms.py 30330230 160          # 38 s
timeout 10m .venv/bin/python workshop/rounds/166/scholar_terms.py 555555555000 96       # 5 s
timeout 10m .venv/bin/python workshop/rounds/166/scholar_terms.py 77777777700000 112    # 6 s
timeout 10m .venv/bin/python workshop/rounds/166/scholar_terms.py 0044055000 120        # 27 s
```

## Prior record
E-393 (Lemma O, "no statement found"), E-415 (open orbit UNVERIFIED), E-400 (Elagin-Lunts, Kikuta-Ouchi-Takahashi; I saw no form of Lemma O in the lists of numbered statements of either). Grep of `research/` for Burban-Kalck's lemma, Gnedin, Huisgen, 1311.0504, Noether-Deuring: nothing. Round 090 saw only the abstract of 2502.14852. So Lemma O is a rediscovery; the sourcing, the descent caveat and the dependency table are new to the record. The Corollary is an application of a published argument (Al-Nofayee-Rickard 1311.0504v1, proof of Theorem 2.1), not a new result; only its use for the cone C is ours. Over a finite field it overlaps with Lemma B of the theorist's submission this round.

## Code changed
None in the library; no tests run. New: `workshop/rounds/166/scholar_terms.py`.

## Next
- chair: E-415's "Lemma U at non-CI LNAs is still not proved" contradicts F-061 as worded. The bounded offset is proved at the six; open are other LNAs, E-375's exact increments and a reason for the certificate. E-393 and E-415 can take the citations.
- theorist: in the pair case, bound the projective terms of nu^{p2 j} C[-q2 j]. Part (a) then gives a return at a multiple of (p2, q2), over any field, which is enough for Theorem C (with the multiple as p2).
- scholar: tubular mutations (Meltzer) as natural maps nu^p[-q] -> id, asked for in round 165, not started.
