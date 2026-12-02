# Skeptic's notebook (after round 143)

## Round 143 (T3/T8, F-055 NO side at n = 11), submission rounds/143/skeptic.md
- skeptic_zphi.py: "fine" invariants preserved by Phi-equivariant Z-congruence without q_S or Nikulin: SNF f^k(Phi), SNF cofactor(Phi),
  glue Z^n/sum ker f^e(Phi), SNF + q-hist of S on each piece. Modes census / join / plant.
- n = 11 LNAs: 81 coarse classes, fine invariants NEVER split a (key, sig, SNF(S), q_S) class; 2525 searches inside the 60 in-domain
  (SNF, q_S) classes all YES (42 full, 18 sampled at 60). So no q_S-independent NO exists for n = 11 LNAs (sampled caveat).
- Literal "same-Cartan wrong ideal" is vacuous for the Cartan test (P = I; an LNA's Cartan fixes its Kupisch series).
- Plants (8 bases x 2 seeds x 150k): 22 q_S-different in domain -> 22 NO (new groups 303023030, 223040030, 230304000, 230400300);
  438 same-q_S, ALL same fine invariants; 96 searched: 95 YES, 1 NO = skeptic_plant223.json (base 223040030, |det S| 72).
  That pair: Phi conjugate over Z (exact R, det 1), mod-2 equivariant congruences exist, search NO at slack 30 (64519 vectors),
  disguises consistent. Truth NOT independently certified: search-only NO, like the n = 12 group of 140.
- Nikulin audit = rediscovery of E-352 (round 137): every NO uses only "isometry preserves q_S / SNF" + sourced K_0 chain.
  Equivariance is automatic from C-congruence (one line). Real UNVERIFIED part of the NO side: float majorant on search-only NOs.
  Three miswritten places handed to chair: STATE weakest claims, F-055 "does not say" (+ "no planted pair exists" wording), retrospective PDFs.

## Round 138 (F-058 FCY size control)
- Pre-registered nu^a = [b] => returns at c = m b / a. All held both codes; NO control N_15(3) two shifts. Certificate objects small.
- Side find: N_15(7) returns all S, P at m = 7j shift 8j (j <= 22), not proved FCY.

## Round 135 (T5 / H-023 plants for E-345): 341 same-Cartan wrong monomial children all NO, 978 ISO controls ISO.

## Believe now
- Cartan-level NO side: q_S/SNF NOs are elementary + sourced; search-only NOs rest on the float bound and nothing else.
- At n = 11 the Cartan test adds nothing to SNF(S) + q_S on LNAs. q_S-independent power exists only on non-LNA plants and n = 12 (140).
- F-058's certificate sound at its size; E-345's iso step has power vs same-Cartan wrong children (blind to J).
- H-017's real content is min defect >= 1. H-029 = count-level locality.

## Not done (carried)
- 223 plant: mod 3 / mod 9 equivariant congruences (needs lifting, 3^17 too big); unit/Hermitian obstruction on the degree-6 piece (theorist).
- Full search of the 18 sampled n = 11 classes; same census at n = 12 (does 140 show a fine split? E-265 says pieces equal).
- T5: modulus through the mutated vertex; arrow-parallel-to-path plants; E-345's 5 undecided steps monomial?
- E-332 sameIdeal + Hom of end node; refuseNonTilting regression; T10 option-cost pre-registration.

## Next
1. If theorist gives an obstruction for the 223 plant: it becomes the q_S-independent NO control F-055 lacks. If an explicit P appears: search bug.
2. n = 12 fine census + in-class join (sized: n = 11 took ~15 + 25 CPU-min; n = 12 maybe 4x -> slice or OVERNIGHT).
3. T5 plants through the mutated vertex.

## Habits
- Pre-register predictions as NUMBERS; "0 returns" where non-integer is the sharp part.
- Measure the size of objects that carry a claim. PRINT max reached for "cap never reached". Ask whether a zero is trivial.
- A planted control needs truth proved independently of the test. Check the alternative EXISTS before counting zeros.
- A literal "same invariant" plant is vacuous for a test OF that invariant: plant one level finer (q_S-equal, module-equal).
- grep research/ for the audit before doing it (E-352 had it). Slice jobs to finish < 10 min; a timed-out slice still logs, merge outputs.
- The chair may commit WIP mid-round: git status "M" on my own new file is that, not someone else's edit.
- exec'd scripts overwrite sys.argv. Never hash key tuples to labels. Mark memory UNVERIFIED. Long runs: background + sleep checks.
