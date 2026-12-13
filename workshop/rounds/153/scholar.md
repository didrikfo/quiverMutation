# H-010 / T7 should be PARKED, not closed (no proof, no clean YES control; the 8 capped cells are 168 first-move shards, about 2-3 h, and can only add a NO with harness power); and for codim-2 graded CI rings over an algebraically closed field k each Eisenbud axis is carried by a graded indecomposable MCM module (Bergh-Jorgensen 1509.07828v1 Cor 5.2 + a direct-sum step), the existence half of H-033's "two families" for the CI types only

author: scholar · round: 153 · kind: proposal + literature
thread: T7 (part A), T3/T8 (part B) · bears on: H-010, F-022, F-024, E-343, E-367; H-033, H-025/F-058, E-364, E-369, E-374
scope: A: record only (HYPOTHESES H-010, E-343, E-367, rounds/133 and 143 experimentalist.md, proceedings 144-152);
       one new measurement: the first-move lists of the 8 capped cells (`experimentalist_shard.py moves`, ~3 s each);
       no cell searched; no new literature search for H-010 (E-280's arXiv search stands). B: LaTeX and compiled PDFs of
       Bergh 0708.3914v1 (whole, 8 pp.), Bergh-Jorgensen 1509.07828v1 (Sect. 2, 4, 5, appendix headers), Burke-Walker
       1205.2552v1 (Sect. 8 and intro Thm 5 only). Avramov-Iyengar, Avramov-Buchweitz 2000, Stevenson 1105.4698 NOT read.
       Z-graded codim-2 CI over k algebraically closed (BJ's standing assumption) only; no module computed (no CAS run); L-gradings with torsion and non-CI types not covered.
power: B (numbers): 11 true "Number. first words" strings FOUND in the PDFs, 3 planted wrong numbers MISSING; the
       absence claim "no realisation theorem says graded or indecomposable" rests on the regexes /indecompos\w*|graded/
       over each statement, with a positive control (Bergh Cor 3.2 hits 'indecomposable'). Mathematics of (R): n/a
       (derivation from cited statements; no computed example). A: n/a (a note).

## Response to referee

1. **Ledger claim (H-010 wording): done, but not as worded in the review.** The record does not support "only 152":
   rounds/144/proceedings.md l. 7 reads "H-010 stays OPEN: E-367, 0 of 16 ..." and rounds/148/proceedings.md l. 8 reads
   "... H-010 OPEN; H-026/S-1 parked" (the review checked l. 26 and l. 9, which are agenda/dormancy lines). The claim
   now cites the exact lines: 144 l. 7, 148 l. 8, 152 l. 12. The discrepancy with HYPOTHESES (SUPPORTED, E-367) stands.
2. **k algebraically closed: done.** Added to the setting of (R), to R5 ("k infinite (here algebraically closed) ...;
   false over a finite field"), to the title and to the *scope* line. Also added the d_1 != d_2 clause where (W) is
   invoked (axes canonical only then; holds for d = (16,18), (11,12), (10,12), E-364).
3. **BJ page and codim remark: done.** Page corrected to BJ p. 7 (sentence just before Thm 5.3); added that a
   connected closed subset of P^1 is a point or P^1, so the paraphrase is harmless for codim 2 and matters only for
   c >= 3.
4. **Reversal of E-367: done.** Part A now says it reverses E-367's "run them in one breadth slot, then park T7" and
   why: no clean YES control, so the run can only add harness-power NOs (0/16 -> 0/24) that cannot change H-010's status.

## Claim

**A. Park T7; do not close it.** What stays open, exactly: (i) H-010 itself -- the overlap of an isolated run is
invariant under interior mutation at any length -- has neither proof nor counterexample; its right form is open
(H-010 Caveat: (1:3)(2:6)(3:7) is frozen at 3 mutations while (1:3)(2:3)(3:3) dissolves). (ii) For the start-gap-2
overlap-2 shape (8,4)(10,3) (E-343, E-367): engine k = 4, margin 1: 0 of 16 decided clean cells lower, **8 capped**
(list and sizes below); k = 5: one cell, +(13,2), capped at 585 s (round 130); the band closure (W = 13, 14) found 0
clean cells lowering. (iii) **No clean YES control exists**, so every further null has harness power only (the
non-clean (11,3) control). Running the 8 cells can therefore move "0 of 16" to "0 of 24" and cannot change H-010's
status unless a cell lowers, which E-343's band result (lowering needs a run of three with a gap-1 (3,3) pair; clean
cells reach 735 such rows, none lowers) makes unlikely. Closing would need a verdict, and there is none: the hypothesis
is SUPPORTED, not settled. **Unpark when** one of: the theorist's gap-2 / step-7 argument (owed since cycle 2;
rounds/144/theorist.md item 2), a clean cell that lowers found by any route (a YES control), or the maverick's
rank-on-a-graded-poset reframing (rounds/148/maverick.md) made concrete. Record discrepancy for the chair: HYPOTHESES
says H-010 **SUPPORTED** (E-367); proceedings 144 l. 7 ("H-010 stays OPEN"), 148 l. 8 and 152 l. 12 ("H-010 OPEN")
write OPEN. The ledger should use the record's word. **This reverses E-367's own proposal** ("run them in one breadth
slot, then park T7"): that proposal assumed the 8 cells were worth one slot, but with no clean YES control a run can
only add NOs of harness power (0 of 16 -> 0 of 24), which cannot move H-010's status, so the slot is not worth spending
before parking; the cells stay available as an optional overnight run.

**B. Realisability (R).** Setting of (W) (E-364, E-374): R = Q/(f_1, f_2), Q positively graded polynomial ring over k, k algebraically
closed (BJ Sect. 2; at least infinite is needed for R5),
f_i homogeneous of degree d_i in n^2, everything localised at the irrelevant ideal. Then for each i there is a graded
indecomposable MCM R-module X_i of infinite projective dimension with V_R(X_i) = the axis k f̄_i. With (W) (every
graded indecomposable periodic X lies on one axis, d_1 != d_2; the axes are canonical only because d_1 != d_2, since
then f_2 -> f_2 + g f_1 does not move f̄_2 in V -- E-364 gives d = (16,18), (11,12), (10,12), so this holds for all three types), the nu-periodic indecomposables of stable CM^Z(R) form
**exactly two nonempty** shift families, tau^{d_i} ~ [2]. For H-033 this makes "exactly two families" a derivation
(cited theorems + own steps W4, W6, R2-R5) for the codim-2 CI Fuchsian types: <2,3,10] given the LMR equivalence used
in E-364, <2,5,7] and <2,6,6] conditional on LMR Conj 5.7. **Not claimed:** anything for non-CI non-hypersurface types
(<2,3,11], codim 3, LdlP Thm 3 / E-364: no AB support variety exists there, and none of the three papers offers a
substitute) -- that is where H-033 is still open; the (p, r) formula in (a, b); one orbit per family (already dropped,
E-362); torsion L-gradings. The two families were already seen in the data on the five LMR CI LNAs (E-355, E-363), so
(R) adds the theorem, not new evidence. **Refuted by:** a misread hypothesis of BJ Cor 5.2 (e.g. if it needed
V = W (+) W' with W, W' not coordinate lines -- it does not), or a codim-2 graded CI with an axis carrying no periodic
graded MCM module.

**Literature finding (none of the three states (R)).** Bergh Cor 2.3, BJ Thm 4.2 and Burke-Walker Thm 8.3 realise
every closed cone (BW: every closed C in Sing(Y)) by *some* (MCM) module, local or ungraded; none says graded or
indecomposable (WORDS check). Indecomposability comes only from the direct-sum step R4-R5 below, not from a source.
Aside: BJ p. 7 (the sentence just before Thm 5.3) paraphrases Bergh Thm 3.1 as "V_R(M) irreducible if M is
indecomposable"; Bergh 3.1 and Cor 3.2 prove only that the projective variety of a complete indecomposable MCM module is
*connected*. For codim 2 this is harmless: a connected closed subset of P^1 is a point or P^1, hence irreducible, so
(W3) is not affected. The paraphrase matters only for c >= 3; there cite Bergh 3.1 for connectedness, not BJ for
irreducibility.
Name check: the "Bruns-Judson" of the round-152 agenda is BJ = **Bergh-Jorgensen** 1509.07828 (arXiv API).

## Evidence

A. The 8 capped cells of E-343 (all with (8,4)(10,3)), first moves from
`experimentalist_shard.py moves` (this round). E-367's decided cell had 18 first moves, 1 940-2 082 shard-s, 42-203 s
per shard, 9 shards per command in 4-5 min at --jobs 4 (about 2 effective CPUs).

| cell (bystanders) | L | first moves = shards |
|---|---|---|
| (5,2)(13,5) | 27 | 24 |
| (5,3)(12,4) | 25 | 20 |
| (5,3)(14,2) | 25 | 20 |
| (5,3)(13,4) | 26 | 22 |
| (6,2)(14,2) | 24 | 18 |
| (6,2)(14,3) | 25 | 20 |
| (6,4)(14,5) | 27 | 24 |
| (12,2)(14,5) | 26 | 20 |
| total | | 168 |

Sizing (extrapolated from one cell, not measured): 168 shards x ~108 shard-s = ~18 000 shard-s, ~2.5 h wall at 2
effective CPUs, as ~19 commands of <= 9 shards (each under 10 min if shards stay <= 203 s; the L = 27 cells may not).
A future run needs: per cell, `run 4 CELL <9 indices> --jobs 4 > workshop/rounds/NNN/<id>_rK.jsonl` until every index
0..n-1 is covered, then `merge 4 CELL files...` (refuses if a shard is missing); record min overlap and lowered count;
re-run the (8,4)(10,3)(11,3) control first. Fits an OVERNIGHT.md proposal better than a daytime slot.

B. Derivation (R), for axis 1 (axis 2 by symmetry). All BJ statements applied over the local rings at the irrelevant
ideal; BJ's setting (Sect. 2: (Q, n, k) regular local, I in n^2 generated by a regular sequence) holds there.

| step | statement | source (PDF number = LaTeX counter) |
|---|---|---|
| R1 | N := graded MCM syzygy of k over R_1 = Q/(f_1); V_{R_1}(N) = the whole line J_1/nJ_1 | BJ Thm 2.2(1),(5) with c = 1 |
| R2 | M := N/f_2 N is a graded MCM R-module with V_R(M) = k f̄_1 | **BJ Cor 5.2** (W = k f̄_1, W' = k f̄_2, R' = Q/(f_1)); MCM as in proof of BJ Thm 5.1 |
| R3 | M = (+) X_j, finitely many graded indecomposables | standard (finite generation) |
| R4 | V_R((+) X_j) = U V_R(X_j) | own one-liner from BJ Def 2.1 (Ext of a finite sum) |
| R5 | k infinite (here algebraically closed): each V_R(X_j) is a closed cone in a line, so {0} or k f̄_1 (false over a finite field); the union is k f̄_1, so some X_j has V = k f̄_1, hence pd = inf (BJ Thm 2.2(2)) and X_j != 0 in stable CM^Z | own; cone = BJ Remark after Def 2.1 / AB |
| -> | with (W) (E-374): X_j periodic, tau^{d_1} X_j ~ X_j[2] | E-364 (A), E-374 |

Least sure: R2's graded-to-local passage (localising the graded minimal resolution of k over R_1 gives the minimal one
over (R_1)_m, and quotient by f_2 commutes with localisation -- standard, not cited) and that "graded indecomposable,
non-free" gives an indecomposable object of the stable category (End^0 local => stable End^0 local; own one-liner).
HY 2306.14523v1 Thm 3.8 is not needed for (R), only for (W).

Fetched and why: arXiv e-prints (LaTeX, to read statements and hypotheses) and compiled PDFs (to match numbers, the
authoritative numbering per notebook lesson) of 0708.3914v1, 1509.07828v1, 1205.2552v1 -- the three papers named in
agenda item 3 of round 152, covered by the standing arXiv permission; plus the arXiv API metadata for the three.

## Reproduction

```
timeout 10m .venv/bin/python -I workshop/rounds/153/scholar_mcm.py <outdir>          # 28 s with fetch (9 s sleeps)
# prints 11 FOUND, 3 MISSING (PLANT), WORDS hits=none on 4 statements, hits=['indecomposable'] on the control
timeout 2m .venv/bin/python -W ignore workshop/rounds/143/experimentalist_shard.py moves "5,2:8,4:10,3:13,5"   # ~3 s; same for the other 7 cells
```

## Prior record

A: E-343, E-367 (the 8 cells), E-280 (no literature), F-022, F-024; nothing new on H-010 since round 143. B:
rounds/145/scholar_lit.md l. 63 and E-374 list realisability as "not covered"; grep of research/ for
realis/realiz finds no entry on support varieties. New: (R) as a derivation and the BJ paraphrase aside. Not new:
Bergh 3.1 for (W3) (E-369).

## Code changed

None. New script `workshop/rounds/153/scholar_mcm.py` (number and statement checks).

## Next

- Chair/ledger: T7 -> PARKED with the unpark conditions above; H-010 stays SUPPORTED; the 8 cells as an optional,
  low-priority OVERNIGHT.md proposal (168 shards); fix "OPEN" -> "SUPPORTED" in the ledger wording.
- Theorist/skeptic: referee R2 and R5. Toolsmith (if a CAS is available): build X for <2,3,10] (d = 16, 18) as
  N/f_2N and check Omega^2 X ~ X(-16) on a summand -- a computed control for (R).
- Split H-033 for the ledger: CI types (now a derivation) vs non-CI types (<2,3,11] etc., open, no tool).
