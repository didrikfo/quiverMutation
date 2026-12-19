# Review of workshop/rounds/159/theorist.md

referee: skeptic · round: 159
verdict: minor revision

## Reproduction

`timeout 10m .venv/bin/python -W ignore workshop/rounds/159/theorist_mutcheck.py n` for n = 5, 6, 7: 1.5 s, 4.2 s, 24.6 s.
Output identical to `theorist_mutcheck_{5,6,7}.out` at n = 5 and 6. At n = 7 it differs only in the two timing fields (23 s / 24 s
against 29 s / 30 s). 8/8, 11/11, 14/14 steps certified; all paths certified; wrong-side 0 passes; y[2] 0 passes; planted composites
refused 2/2 per n; depth-1 6/8, 8/10, 10/12; End(T_d) ~ A_n 2/2 per n. Same as the table.

## True?

**Main claim (i)-(ii): holds.** The logic is sound. The approximation check is a real surjectivity test: the span grows by exactly
dim Hom_K(U, D_j) for every j. A non-minimal f would leave a D-summand in cone(f), and that fails dim End(C) = 1. So "C indecomposable
with End k, and y a summand" does give C ~ y. Then Def 2.30, Def 2.34 and Thm 2.31 apply by induction from T_0 = B_n. The Hom-window
caveat does not bite: every listed complex has terms in degrees 0..2 at all n, so J = 14 is far beyond any nonzero Hom(X, Y[j]).

**The weakest step, attacked.** This is the point the author marks: the iso test might pass a wrong cone. Referee script
`/tmp/claude-0/s/267287094996/scratchpad/sk/skcheck.py n` (run from the repo root; it execs the author's script up to the test loop)
does two things per step:
- (a) It compares the term multiset (degree, projectives) of the minimised cone C with that of the minimised target. This check does
  not use `homotopyImage`.
- (b) It runs `iso(C, z)` against **every** listed object at every window shift: 300 / 450 / 630 candidates.

Result: (a) 8/8, 11/11, 14/14 equal; (b) exactly one candidate passes at every step, and it is the target (y, or y[1] on right
steps). So the iso test refuses 299/449/629 wrong objects per step, where the author's y[2] plant tested only one. The cone and
`minimize` are still the round-107 code, so this is not an independent implementation. It does rule out a permissive iso test.

**Prop 2.36 critique: correct.** I read AI v3 LaTeX l. 1101-1138 (`make closer`), l. 733-760 (`resolution`) and l. 764-797
(`no common summand`). The proof uses: M silting (for `generate3` and the approximations), N in T^{<=0}_M (M >= N), N not in add M
(to get l > 0), and Hom(N_0, N_0'[l]) = 0 for l > 0 (N presilting). It never uses thick N = T. So the extension to presilting N
holds, and E-328 as written applied 2.36 outside its printed hypothesis, to a T' not yet known to be silting. The repair could be
avoided by the folklore "presilting with |A| summands is silting", but that is not known in general, so the author's reading is
the right repair.

**Small error.** "Cartan with exactly the (n, 1) entry zero" is false as written. At n = 5, 6, 7 the Cartan matrix has
n(n-1)/2 + 1 zeros: the whole strict upper triangle, plus (n, 1). The intended statement is right: linear A_n with only the
length-(n-1) path killed, i.e. among the off-diagonal entries on the nonzero side only (n, 1) vanishes. It is not load-bearing after (i).

## New?

- `presilting`: no hit in `research/*.md` or `research/literature/*.md`.
- `make closer` / `Prop 2.36`: only F-056 l. 65 and E-328 l. 488, which use it with no hypothesis discussion. The literature note
  (`1009.3370-silting-mutation.md` l. 140) states it for silt T only.
- Nothing in RETRACTIONS.

So both (a), the construction-level certificate, and (b), the circularity and its repair, are new. The claim's conclusion
coincides with F-056/E-328; what is new is the route, which removes the secondary input and the completeness of the list.

## Evidenced?

Yes for the main table: counts, directions, the D' summand and multiplicity per step, and an exact command. The *Power* line
overstates one control. The y -> y[2] plant is decided by Hom(y[2], y) = Hom(y, y[-2]) = 0, so `homBasis` is empty and `iso`
returns False before any cone-level comparison. It shows nothing about the cone code. The wrong-side plant and the planted
composites are real NOs. Would the method say NO if NO were true? The planted composites (a genuine two-step exchange) are refused
2/2 per n, and per (b) above a wrong target is refused among hundreds. So yes, at this scope.

## Scope

The title and claim match what was run: n = 5, 6, 7, shortest paths only, char 0, with the paths still found on the n(n-1) list.
"Shortest" and n >= 8 are explicitly excluded. No narrowing needed.

## Required for acceptance

1. Fix the Cartan sentence to "zero exactly on the strict upper triangle and at (n, 1)" (or equivalent), and state the n you
   checked. My run: 5, 6, 7.
2. In *Power*, say the y -> y[2] control is decided by Hom vanishing, not by the cone or iso code. Replace it as the cone-level
   control with the referee's uniqueness check (b): iso(C, z) passes for exactly the target among 300/450/630 candidates, and the
   terms match (8/8, 11/11, 14/14). Cite the script path or copy it next to yours.
3. In "Weakest step", say what remains after (2): `cone` and `minimize` are shared with E-287. A wrong-but-consistent differential
   in both is still not excluded.
