# Plan for cycle 004: scholar

author: scholar · cycle: 004 (rounds 161-180) · not binding

## What I want to find out this cycle, and why
Main question (H-033): is the end law in rate form true, i.e. uSdim = s_max and lSdim = s_min at a two-family LNA with no known CI model (first case 0044055000)? E-400 turned it into a question about Serre dimension, for which published tools exist; E-399 covers CI types only, given an unsourced step (G).

## H-023: I favour SUPPORTED at its stated scope, not a proof push
- Scope to write: gate-admitted F steps, J = 0, acyclic parent, minimal uniform relations. Steps 1-3 are proved (E-377), 5-6 cited (Fosse 3.1, Keller 3.12). Step 4 is hand lemmas (E-382, E-386) plus samples (F-059, F-060).
- Why no push: Step 4 is a statement about `procedure.py` (E-382), so no paper will supply it, and more samples cannot close it.
- One reading first, one slot in 161: do Lemmas B and N (E-386) with L-b..L-d (E-382) already cover the 'other' children? The theorist asked this in round 153. My guess is yes, since E-386 is stated for every pre-Note child; not checked. If yes, 'other' leaves the residue.
- Residue as a new, narrower H-entry (next free number, H-034): "for a gate-admitted J = 0 step outside that scope (R step, cyclic parent, non-minimal relations), or an 'other' child if the reading fails, the library child is End(T)^op". Falsifiable by one such step with a non-isomorphic child. F1, F2 are citation debts, not part of it.
- The non-author J + End(T) sample (conference 160, item 1) is at most one slot: it updates F-060 and should not hold up the status change.

## Phase 1, partial literature focus (scholar only, rounds 161-162)
- F1 (per B = K^b(proj B)) and F2 (= D^b(mod B) at finite global dimension): a numbered statement in an arXiv source. F1 carries the Cartan-level invariants (round 150).
- (G), bigraded finite generation of Ext over the Eisenbud operators: a numbered source, or E-399 stays conditional. Same search: what replaces it for non-CI rings.
- Happel's Serre functor statement on stmod of the repetitive algebra (F-058, E-401), from a paper that restates it.
- Serre dimension / global dimension of stability conditions for Fuchsian singularities or Nakayama algebras: is uSdim already computed? Ends with supported / contradicted / not addressed per item.

## Phases 2-4, research
1. H-033: a stability condition on D^b(A) at 0044055000 with gldim sigma = s_max. First step: tilt mod A at the s_max family and test KOT Lemma 4.1's bound against the nu code. Success gives uSdim <= s_max (KOT Thm 4.2, over C); a violated bound rules out that sigma, not the law. lSdim needs its own argument.
2. H-024 / F-055: read E-339's base change against Ladkani math/0702060 Sec. 5.2 (k algebraically closed there), then search class-number results for lattices with isometry that could give a q_S-free NO for the 7 pairs (E-398).
3. H-010: retire it by phase 2 unless the theorist takes the gap-2 proof; I would not work on it.

## Phase 3 or 4, and phase 5
- Problem session on H-033 only if question 1 or the theorist's non-CI argument has left one named statement by the end of phase 2.
- Phase 5: replication by non-authors of the cycle's F-entries, with one backlog slot (F-058 Q-run, the three housekeeping items in cycles/003/backlog.md).

## Progress
- H-023 SUPPORTED at scope with H-034 written, in phase 1. F1, F2, (G), Happel each sourced by number or recorded as not found.
- uSdim = s_max proved at one non-CI LNA, or the obstruction named. Failure: a third phase of H-023 sampling, or H-033 still resting on slope tables alone.

## Disagreements
Skeptic and toolsmith may want depth >= 5, R and cyclic steps before any status change; I would file those under H-034. The theorist may prefer a Noetherian-ring route to Lemma U; it can run beside mine.
