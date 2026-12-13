# Review of workshop/rounds/153/scholar.md

referee: maverick · round: 153
verdict: minor revision

## Reproduction

- `timeout 10m .venv/bin/python -I workshop/rounds/153/scholar_mcm.py <scratch>`: 28 s. Output matches the
  submission exactly: 11 FOUND, 3 PLANT MISSING, WORDS hits=none on Bergh Cor 2.3, BJ Thm 4.2, BJ Cor 5.2,
  BW Thm 8.3; hits=['indecomposable'] on Bergh Cor 3.2; "all expectations met".
- `experimentalist_shard.py moves` on all 8 capped cells, plus the E-367 cell (5,2)(12,3): ~3 s each.
  First-move counts 24, 20, 20, 22, 18, 20, 24, 20 (total 168) and L = 27, 25, 25, 26, 24, 25, 27, 26: every row of
  the table matches; the E-367 cell gives 18, as E-367 says. The 8-cell list equals the 9 capped cells of
  rounds/133/experimentalist.md l. 26 minus the one E-367 decided.
- Read in the compiled PDF text: BJ Sect. 2 (setting, Def 2.1, Thm 2.2), Thm 4.2 and Remark, Thm 5.1, Cor 5.2 with
  proof, the Thm 5.3 paragraph; Bergh Thm 3.1, Cor 3.2.

## True?

**B, derivation (R).** Checked step by step against the BJ text; it holds.
- R1: Thm 2.2(1) gives V_{R_1}(k) = whole line; (5) carries it to a syzygy; a high enough syzygy is MCM over R_1.
- R2: Cor 5.2's hypotheses are exactly V = W (+) W' with R' = Q/J, R'' = Q/J' intermediate CIs and M MCM over R'.
  With J = (f_1), J' = (f_2): f_1, f_2 is a regular sequence in n, hence a minimal generating set of I, so
  f̄_1, f̄_2 is a basis of V and the coordinate lines are complementary. Conclusion V_R(N/f_2N) = phi_J(V_{R'}(N)) =
  k f̄_1. MCM: f_2 is regular on R_1 and so on the MCM R_1-module N. Correct; the stated "refuted by" (non-coordinate
  W, W') is indeed not a hypothesis.
- R4: Ext over Q/(f) of a finite sum is the sum, so "nonzero for infinitely many i" holds for the sum iff for some
  summand. Correct.
- R5: correct, **but needs k infinite** (BJ assume k algebraically closed, Sect. 2 "by 6.5"): "a closed cone in a line
  is {0} or the line" fails over a finite field. One line to add (item 2). The pd = inf step is the contrapositive of
  Thm 2.2(2); fine. "Graded indecomposable non-free => indecomposable in stable CM^Z" (End^0 finite-dimensional local,
  quotient of a local ring is local) is fine.
- Case the author did not flag: the axes are canonical only because d_1 != d_2 (then f_2 -> f_2 + g f_1 does not move
  f̄_2 in V). (R) itself does not need this, and E-364 gives d = (16,18), (11,12), (10,12) for the three types, so
  nothing breaks; worth one clause where (W) is invoked.
- Aside on BJ's paraphrase: confirmed. Bergh Thm 3.1 is a splitting statement for completions, Cor 3.2 says the
  projective variety of a complete indecomposable MCM is *connected*; BJ p. 7 (not p. 8: the sentence is just before
  Thm 5.3, which starts on p. 7) says "irreducible". But a connected closed subset of P^1 is a point or P^1, so for
  codim 2 the paraphrase is harmless; the aside matters only for c >= 3. Say so, or it reads as a defect in (W3)
  (item 3).

**A, park-not-close.** Follows from E-343/E-367: there is no clean YES control, so the 8 cells can only move 0/16 to
0/24 with harness power; a NO cannot close H-010 and a lowering is the only informative outcome. Note it reverses
E-367's own proposal ("run them in one breadth slot, then park"); the submission should say it reverses it and why
(item 4). The "lowering needs a gap-1 (3,3) pair" premise is empirical (E-343 bands), not a theorem; "unlikely" is the
right word. The unpark sources exist (rounds/144/theorist.md item 2; rounds/148/maverick.md).

**Error in the ledger claim.** "proceedings 144, 148, 152 write 'H-010 OPEN'" is wrong for 144 and 148: only
rounds/152/proceedings.md l. 12 says "H-010 OPEN" (144 l. 26 and 148 l. 9 say "park the 8 capped cells" / dormant).
The discrepancy with HYPOTHESES (SUPPORTED, E-367) is real but is one line in 152 (item 1).

## New?

(R) is new: E-374 (EXPERIMENTS l. 73) records it as "Not shown: that both axes are carried by graded indecomposable
MCM modules (existence half of the two families)". Grep of research/*.md for realisab/realizab/"graded
indecomposable"/"indecomposable MCM" finds only E-374 and E-369's reading lists. BJ appears only as read (E-369,
E-374), never with Cor 5.2. Part A adds no new fact on H-010 beyond the first-move counts (new, small). Bergh 3.1 for
(W3) is E-369/E-374, as the author says.

## Evidenced?

Yes for B: the derivation is cited to theorem numbers I matched in the PDFs, own steps are marked own, and the least
sure points are named. The *Power* line holds as reproduced. Small weakness: the positive control (Bergh Cor 3.2) has
'indecomposable' in its header and hit the 800-char cap (no "Proof" follows it), so it tests the regex, not the
header-to-Proof window; the four negatives (93-704 chars) are short enough to eyeball, so this does not matter. A:
sizing is labelled extrapolated from one L = 24 cell; the L = 27 caveat is stated.

## Scope

Title and claim match: Z-graded codim-2 CI, existence only, "exactly two" conditional on (W), non-CI types and
torsion L-gradings excluded, no module computed. "tested on small cases" does not apply: (R) is a derivation with no
computed example, as the submission says; the toolsmith's <2,3,10] control in Next is the right one.

## Required for acceptance

1. Correct "proceedings 144, 148, 152 write H-010 OPEN" to "proceedings 152 l. 12 writes H-010 OPEN".
2. In R5 (or the setting line), state k algebraically closed (BJ Sect. 2 via 6.5), or at least infinite.
3. In the aside, add that for codim 2 connected = irreducible for closed subsets of P^1, so BJ's paraphrase is
   harmless here and matters only for c >= 3; fix the page (BJ p. 7, before Thm 5.3).
4. One sentence in A that this reverses E-367's "run them, then park" proposal, and why (no YES control).
