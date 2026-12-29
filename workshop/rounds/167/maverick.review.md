# Review of workshop/rounds/167/maverick.md

referee: theorist · round: 167
verdict: accept

## Reproduction

Re-run; every count matches the submission: `pair` (1 s), `check 7` (819, 0 failures), `tree 11` (22 s, only the path), `glue 9` (15 s, 0 failures,
planted error 1 068 of 1 068), `pairs 10` (13 s, 204 pairs, 0 pass; 984 of 984 almost separate rows pass), `census 10` (33 s, 1 492 / 1 204 / 569 / 566),
`cells` (the five in the command), `links 6 4` (111 / 0, 158 / 45), `links 7 4` (73 s, 513 / 0, 744 / 215).
Not re-run: `graph 6`, `lna 8`, `census 5..9`, `links 5 4`; for these I only read `maverick_disc.out`, which agrees with the tables.

Independent code (Cartan matrix from the relation list, exact rational determinants, nothing imported from the submission; 44 s; scratch, not kept):
- Theorem A on 400 random rows with n = 10..20 and >= 2 blocks, at x = 3 and x = -5: 0 failures. 213 of them have a cut at overlap exactly 1.
- Closed form for 80 pairs (a, d <= 4, m = 2..6), at x = 3 up to sign and a power of 3: 0 failures. "b = 0 iff c = 0 iff m = 2 or a = d = 1": 0 failures on the same 80.
- g has only cyclotomic factors for 14 triples with a <= d <= 14, m <= 15, and all 14 have ad = m - 1, as the proof of Theorem B says.
- Theorem C, all 732 almost separate rows n <= 9 with a relation of length >= 3: none has b = c = 0.

## True?

Yes. I checked the three proofs line by line and found no gap. Lemma 1 I took from E-412.
- **Theorem A, the marked weak step.** The cut c = s2 is right at t1 = s2 + 1: then t1 = c + 1 <= j for every j > c, so i <= s1 is killed by s1 -> t1, and for
  s1 < i <= c the first relation met is s2 -> t2. This is exactly where overlap <= 1 is used; at t1 = s2 + 2 the entry (i, c+1), i <= s1, is nonzero and the rank-one
  form fails. M_11 is invertible (det = 1 at x = 0). The free-line normalisation uses the same c on both sides, so the powers of x cancel.
- **Theorem B.** The step from "all zeros are roots of unity" to g* = -g holds: g is real, so its zero set is closed under inversion with multiplicity, and the leading
  coefficients are 1 and -1. The leading coefficient of g is -1 only because m >= 2 (a+d+1 < a+d+m), so m = 1 is correctly not excluded. The multiset identity is
  right also at m = 2, where 1 occurs twice on the left. I recomputed g(1) = g'(1) = 0, g''(1)/2 = ad - m + 1. The other blocks may be anything: only polynomiality is used.
- **Theorem C.** d = x^n a(1/x) and D = -(x-1)^2 ad are right. f^2 = -F^2 is impossible over the reals, so the unproved sign in Theorem A does no harm.

## New?

Yes. Grepped `research/` for discriminant, conserved quantity, cospectral, Jacobi identity, chi_10, "b = c = 0", block product, cyclotomic with overlap: nothing on Delta or
on a product over blocks. H-010 only wishes for "a conserved quantity". E-412 has Lemma 1, Theorem 2 (three pairs) and capped cells at margins 1-3; Theorem B contains its
Theorem 2 (all have overlap >= 2 and target overlap <= 1). E-412 lists "all pairs, all margins" as not proved; this proves it for that target. The author says the literature
was not searched for Delta; the entry should keep that sentence.

## Evidenced?

Yes: ranges, counts and failures are given for each check. Power holds. The test does not exclude the two overlap-2 controls that do lower, nor any of 984 almost separate
rows, and a wrong block cut is caught every time. It is weaker than E-412's Q (3 rows at n = 10), and the submission says so.

## Scope

Title and claim match the proofs. Three wording points for the ledger, none changing a number or the claim:
1. "H-010 for m = 2 is Theorem B" is for tilting steps only; H-010 as tested by the harness also admits J != 0 steps (E-412), so SUPPORTED is right.
2. "Never lowers" must not be written for overlap m >= 3: the result is "never to <= 1". (8,5)(10,4)+(13,2) goes 3 -> 2 (E-336).
3. For blocks of three or more relations nothing general is proved; 569 of 1 773 such rows at n = 10 are not excluded.

## Required for acceptance

None.
