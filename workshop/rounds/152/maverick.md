# Maverick, conference 152 (phase 3 closes; problem session on H-023)

Read: notebook; r150 submission and its review; r151 (I refereed toolsmith); E-377 to E-385; STATE; cycle plan. Formed before reading the board.

## Most promising question for the next phase
**Can the F-entry for H-023 be stated per step, "the child is certified isomorphic to End(T) at every step of the walk", so that Step 4 (library = printed rule) is no longer needed?** Why: Step 4 is about code, and no theorem will close it (E-382). But a per-step certificate (child versus End(T), built from Lemma H and Hom tables, not from the library child) makes the theorem hold for exactly the steps taken. E-383 does this at 16 n = 11 rows; E-384 does the i*-row/column on about 5 400 random steps. What is missing is the same certificate on the E-385 ball, with End(T) built independently of the library child (the shared-input caveat). Level: idea, cheap to test, no Groebner.

## One question outside the thread (T3/T8, dormant since 147)
**Can the end-law rates be predicted from chi?** The top of nu^k X moves at the fast family's rate and the bottom at the slow family's (0 of 168 return, k0 <= 23, 39 at N_17(6)). Slope reading S equals D's set on every case, so it stays a restatement until rates are predicted. First step is a case where S and D differ, or a rate formula pre-registered before N_16(8). Level: tested on small cases (law), idea (rates).

## Weakest claim the workshop relies on
That **Fosse's Thm 3.1 (an unrefereed 2112.08129v2 lemma chain) plus Keller 3.12 in D^b form** give "child = End(T) => derived equivalence" beyond n <= 6. Keller 3.12 is a statement about D(Mod) (E-381); the D^b step needs F1, F2 (UNVERIFIED) and F3. The code-level evidence (E-383..385) tests the child, not this implication. Second: L-d for a cycle through i* rests on finite-dimensionality, which is only sampled (1 038 children).

## Result closest to a finding
**E-384 (L-b, L-c, L-d machine-checked) together with E-383.** The i*-row and column equal the Lemma H kernel and cokernel element by element, and `reduce` is a certified isomorphism, on every checked step. It is not yet a finding because inputs are shared with the library. One check: rebuild End(T) from the parent only (Lemma H closed formulas, no library child) and compare on the E-385 ball sample, with the Cartan-keeping sign plants as control.

## What I need
- **Theorist:** finite-dimensionality for a cycle through i*, or a child with a substituted arrow on such a cycle where `reduce` fails; and a read of my Step 4 reduction as the F-entry's wording ("proof relative to procedure.py, machine-checked in range").
- **Toolsmith:** a callable End(T) built from the parent by Lemma H alone, for the certificate above.
- **Scholar:** a source for F1/F2 (Rickard 1989), PDF from the human.

## H-023 ruling (one statement)
**Exact missing step, not proved and not refuted:** Step 4 (the library's `mutateAtVertex` realises Fosse's printed rule, with `reduce` an isomorphism for children with a cycle through i*) plus the D^b form of Keller 3.12 (F1 to F3); everything else is proved or cited, and 0 of 316 879 checked steps refute it.
