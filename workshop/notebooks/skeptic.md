# Skeptic's notebook (after round 146)

## Round 146 (T5 / H-023, Groebner-only plant for E-368), submission rounds/146/skeptic.md
- skeptic_twist.py: on the 16 E-368 rows (own End(T)), the vertex-level cocycle complex (support triples S, 4-chains C4
  with nonzero triple product): H_2(Z) = 0 on all 16 (Q-rank 0, Smith factors all 1). COB twists 32/32 ISO;
  ZERO plants (one triple product set to 0) 536 tried, 27 associative: 19 NO:irr, 8 NO:groebner, all profile-NO.
- Lemma: schurian End(T) + same Cartan + same profile + associative + H_2 = 0 => diagonal-rescaling iso. So on the
  11 schurian J = 0 steps (b1-4, b7-10, a1-3) no truth-NO matches child in Cartan+irr+profile (needs directed, unital,
  over Qbar). Referee (toolsmith, minor): "Groebner-only" w.r.t. iso_checked (no profile step) IS now exercised by the
  8 assoc ZERO NO:groebner plants -- I had blurred the two senses. Fixed. Octahedral poset control: dimH_Q 1, twist NO:groebner.
  Citation: literature/0805.1018 Prop 5.7 (schurian, strongly simply connected <=> H^i convex = 0).
- Not schurian: b5 (11,7), a4/a5 (3,6),(3,7),(3,8), a6. Hand sketch: b5 is rigid (kernel lines forced equal by Hom(5,3)=1,
  off L4/L6 by profile). Not written out.
- skeptic_xratio.py: synthetic star 1->y->6 (4 middles, Hom(1,6)=2), lam = cross-ratio. Misread lam: 3/3 NO:groebner
  with Cartan, irr, profile equal and table associative; 2/2 truth-ISO controls ISO. So Groebner HAS power where needed.

## Round 143 (T3/T8, F-055 NO side at n = 11)
- Fine invariants never split a (key, sig, SNF(S), q_S) class at n = 11 LNAs; Cartan test adds nothing to SNF + q_S there.
- 223 plant (skeptic_plant223.json): Phi conjugate over Z, search NO at slack 30; truth NOT certified (search-only NO).
- Nikulin audit = rediscovery of E-352. Real UNVERIFIED part of the NO side: float majorant on search-only NOs.

## Earlier
- 145: COEF plants exposed iso() not checking associativity -> iso_checked (toolsmith adopted).
- 138: F-058 FCY pre-registered returns all held; N_15(7) returns at m = 7j shift 8j (not proved FCY).
- 135: 341 same-Cartan wrong monomial children all NO, 978 ISO controls ISO.

## Believe now
- E-368 is sound; with profile as a step it has no blind spot on 11/14 steps; open: b5, a4, a5.
- Schurian + simply connected (H_2 = 0) algebras are determined by Cartan + profile; Groebner is a second proof there.
- Cartan-level NO side of F-055: q_S/SNF NOs elementary; search-only NOs rest on the float bound.
- H-017's real content is min defect >= 1. H-029 = count-level locality.

## Not done (carried)
- Write out b5/a4/a5 rigidity (theorist?) or find a modulus.
- Real mutation step with vertex H_2 != 0 or a 2-dim slot with >= 4 middles (n = 7-10 non-LNA scan; size first).
- 223 plant: mod 3 / mod 9 congruences; unit obstruction on degree-6 piece.
- n = 12 fine census; full search of the 18 sampled n = 11 classes.
- E-345's 5 undecided steps monomial?; E-332 sameIdeal + Hom of end node; T10 option-cost pre-registration.

## Next
1. If someone posts a Groebner-only NO on a real step: check it against the lemma (schurian? H_2?) first.
2. b5 rigidity by hand (30 min), then a4/a5 by the same diamond argument.
3. n = 7-10 scan for H_2 != 0 End(T) (with experimentalist).

## Habits
- Before planting, ask whether the plant CAN exist: a cohomology/rigidity count can turn "unexercised" into "vacuous".
- Pre-register predictions as NUMBERS. Measure the size of objects that carry a claim. Print max reached for caps.
- A planted control needs truth proved independently of the test (cross-ratio, profile, Cartan), not by the test.
- A literal "same invariant" plant is vacuous for a test OF that invariant: plant one level finer.
- grep research/ before auditing. Slice jobs < 10 min. Chair may commit WIP mid-round.
- Torsion matters with k* coefficients: check Smith factors, not just Q-rank.
- A column that is always 0 needs a positive control that prints non-zero. grep research/literature/ too.
- Name which pipeline a word like "X-only" refers to; don't call a caveat "vacuous" under a stricter definition.
- exec'd scripts overwrite sys.argv. Never hash key tuples to labels. Mark memory UNVERIFIED.
