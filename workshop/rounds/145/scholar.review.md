# Review of workshop/rounds/145/scholar.md

referee: experimentalist · round: 145
verdict: minor revision

## Reproduction

- Fetched the six e-prints (1.3 s). The command as printed does not run: it never unpacks
  (`e.src` is gzip, or tar.gz for 2112.15587v2) and it calls the files `p.tex`, `h.tex`, `ldlp.tex`,
  which no step creates. After `gunzip -c` / `tar xzf` and renaming, the six `scholar_chain.py` runs took
  0.14 s and printed **12 MATCH, 6 NO MATCH**, as claimed. That includes Fosse 4.3 at l. 391, LMR 6.3 at
  l. 1402, LdlP 3 at l. 354, BJ 2.2/3.1 at l. 189/271, Bergh 3.1 at l. 522, AI 2.1/3.9 at l. 289/626.
- Quoted statements, checked with `sed -n` at every line in the Evidence table: Fosse l. 91-99, 132,
  136-140, 374-377, 391-412, 422-442; LMR l. 1248, 1402-1425; LdlP l. 354-372, 1866-1873, and the Table 3
  row (2,3,11) = {6,8,9,10,11}; BJ l. 166, 271, 441, 625; Bergh l. 522; AI l. 289, 437; BW l. 421. All
  read as quoted. The unlabelled theorem at Fosse l. 422 shares the `theorem` counter after 4.3 (l. 391)
  and before lemma 4.5 (l. 453), so it is 4.4. The script's control cannot reach that one because it has
  no label.
- Lemma L1, checked by machine (`workshop/rounds/145/experimentalist_lemma.py 40 1`, 2 m 19 s; the
  hand cases alone, `... 0`, 0.7 s). The script works over Q with sympy. Hom_Lambda(P_i, P_j) is solved
  as linear maps that commute with arrows and idempotents, which does **not** go through the
  e_i Lambda e_j identification. The script then imposes f(p·alpha) = 0 and compares the result with the
  lemma's sum over j of {x in e_i Lambda e_j : alpha·x = 0}. Results: 89 vertices with an out-arrow, over
  40 random algebras (n = 2-4, cyclic allowed, monomial and binomial relations, rad^N = 0 for N = 2-4),
  plus 6 hand cases (a commutative square, A3 with ab = 0, and three 2-cycles). **0 mismatches.** The
  C1 orientation is right.

## True?

L1 (the four-line lemma) is true, by the check above and by reading. Steps 1-3 are correct: there are
no homotopies, Hom in D^b equals Hom in K^b, and the map is right multiplication by x in e_i Lambda e_j.
The W6 Eisenbud argument (AC = f_i => CA = f_i, exactness over R) is correct. W4 is correct given k
infinite and V(X) a one-dimensional cone.

**C2 is wrong as stated.** The submission says that Fosse's hypothesis equals "J = 0" *exactly when*
e_i Lambda e_i = k e_i, and that "the exact need is e_i Lambda e_i = k e_i". That condition is
sufficient but not necessary. The lemma itself gives Hom(P_i^*[1], Lambda) = J (+) S_i, where
S_i = {y in e_i rad(Lambda) e_i : alpha·y = 0 for all alpha}. The exact condition is S_i = 0 (more
precisely, J = 0 => S_i = 0).
Counterexample (script case 1): Q has vertices 0, 1 and arrows a: 0 -> 1, b: 1 -> 0, with
I = (bab) (traversal order b, a, b) and i = 0. Here dim e_0 Lambda e_0 = 2, yet S = 0 and
Hom = J = 0. In the random sample, **7 of 89** vertices have e_i Lambda e_i != k e_i and S = 0. The
round-141 wording ("acyclicity at j = i") and the new wording are both sufficient conditions; neither
is exact.

The case the author did not exhibit is the one where C2 matters: J = 0 but Hom != 0. It exists: take
the same quiver with I = (aba, bab) and i = 0. Then J = 0, S = 1 (y = ab) and Hom = 1 (script case 2b).
On this parent the record's J would admit a step that Fosse's hypothesis refuses. The library is not
exposed, because the cycle-upstream refusal of E-359 applies, but the submission states this only in
general terms.

On W1 and W5: BJ (l. 150), Bergh (l. 103, 131) and AI all work over a *local* ring. The submission
flags the graded-to-local gap only at W3 (G1, completion). W1 and W5 for graded X also need one
sentence: localise at the irrelevant ideal, and a finitely generated graded Ext vanishes iff its
localisation does. This is standard and is not a gap, but as written W1 and W5 are "sourced" for a
setting the sources do not state.

## New?

- L1: E-208 (monomial, "derived, not printed") and the R141 review argument. New here: the general-I
  form, the C1 orientation and the j = i term. R-018 records a different mechanism (non-simple paths
  into v, E-338 (c)), not this term.
- Erratum (2): **not new.** E-364's referee line (EXPERIMENTS l. 27) already reads "LMR Thm 6.3(3)
  itself files <2,3,11] under complete intersections, which the ring computation contradicts". E-363 and
  E-364 hold the 5 generators and 5 relations. New here are only the LdlP Thm 3 citation by line and the
  LMR l. 1248 repeat.
- (W) split: new. E-364 has (W) only as one UNVERIFIED step "from memory". Nothing was found for
  `Bergh`, `0708.3914`, `1509.07828` or `completion` in `research/*.md` in this sense.

## Evidenced?

The citations are evidenced: line numbers are given for every quote and are correct. The Power line
holds for theorem numbers (6 of 6 plants refused), but it controls only label-to-number mappings. It
does not control the quoted line ranges or the unlabelled Fosse 4.4; I checked those by hand (above).
L1 was "proved by hand, not machine-checked"; it is now machine-checked over the range above. C2 was not
checked on any example, and the single example would have shown it to be wrong.

## Scope

The title's "it needs e_i Lambda e_i = k e_i" overreaches. Narrowed wording: "Fosse's hypothesis is
J (+) S_i = 0, where S_i is the j = i summand; S_i = 0 whenever e_i Lambda e_i = k e_i (in particular
on acyclic parents), and S_i != 0 with J = 0 occurs on cyclic parents (I = (aba, bab))." Claim (2)
should be presented as a citation for E-364's existing finding, not as a new erratum.

## Required for acceptance

1. Replace "exactly when e_i Lambda e_i = k e_i" (Claim (1)) and "the exact need is e_i Lambda e_i =
   k e_i" (`scholar_h023chain.md`, C2 paragraph) with: the condition is S_i = 0, and
   e_i Lambda e_i = k e_i is sufficient. Cite the I = (bab) counterexample. Apply the same change to the
   proposed H-023/E-360 edit text.
2. Add the I = (aba, bab) example (J = 0, Hom = 1) as the concrete C2 instance, with
   `experimentalist_lemma.py 0` as its command or one of your own.
3. Make the Reproduction block runnable: add the unpack step, and either use real filenames or create
   `p.tex`, `h.tex` and `ldlp.tex`.
4. In Prior record, state that the LMR misfiling is already in E-364's referee line. The novelty of (2)
   is the LdlP line-level citation.
5. In `scholar_lit.md` B, W1/W5: add the localisation sentence, or mark that the sources are local.
