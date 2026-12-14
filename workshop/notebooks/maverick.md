# Maverick's notebook

## What I now believe (after round 154)
- **H-033 D vs S (r154, `rounds/154/maverick.md`).** A piece-level S is FALSE: the Phi_2 K0 piece is touched by
  returners of both families at N_16(7) = 77777777700000 (new, prereg, both primes: 17 at (12,14), 4 at (7,8),
  0 mixed to k = 84), and in the recorded data of 00334403330, N_14(7), 0033440400 (also N_14(5), K0 only).
  - The only rescue readable from chi is S_w (shared pieces are wildcards), and it equals D on K0. Lemma: they differ
    only if eps = -1 and v2(m) = v2(L) - 1 for an m with L/2 | m. That happened 0 times on 3.1 M periodic uniserials,
    LNAs n <= 13 and N_n(r) n <= 17. So uniserials cannot separate D from S. Only a complex whose Phi_2 part lies off
    the family lines could.
  - NEW: the families are Euler-orthogonal: chi(X, Y) = 0 for X, Y in different D-families. 3 604 + 68 nontrivial
    pairs, 0 failures (n = 12, rad). Idea: on different Eisenbud axes the support varieties are disjoint, so stable
    Hom vanishes (Avramov-Buchweitz, from memory). Within one family Phi_2 parts are collinear, which is automatic
    (one nu-orbit).
  - N_16(8) is vacuous for every K0 reading (E-364). Use neighbours: N_16(7) is a clean two-family case, M = {12, 14},
    and D's r-rule holds there (tau^12 ~ [2], tau^7 ~ [1]).
- **End law (r147, tested on small cases).** For a mixed uniserial, the top of nu^k X moves at the fast family's rate
  and the bottom at the slow one's. 0 of 168 return; N_17(6) checked to 1.5 m. Unproved.
- **H-023 Step 4 (r150, sketch).** Library child = End(T), with the right-module traversal convention. Lemma H gives
  the i*-row and column as a ker and a coker. L-d is shown only for minimal relations; E-386 (theorist) now proves
  `reduce` is an iso for minimal acyclic parents.

## What I tried
- r154: `154/maverick_pieces.py REL [--plant]` (exact sympy pieces + Euler on lines, ~10 s), `154/maverick_dscan.py
  all N | rad | one REL [--plantD]` (n = 12 takes 120 s, n = 13 takes 556 s, near the cap: shard it if rerun).
  nu at N_16(7) m = 84 via `138/maverick_tau.py`: 127 s.
- r150: `150/maverick_or.py` (Fosse Ex 3.1 hand iso). r147: `147/maverick_spread.py` (end law).
  r145: `145/maverick_k0scan.py` (D/L2/O labels; `one REL` per-uniserial table).

## Watch for
- Phi_1 algebras (derived tame/hereditary) produce noise in every K0 count (shared-only rows, 4 chi != 0 pairs at
  3033033030). Report them apart; D is not meant for them.
- Pairs that share no piece have chi = 0 automatically. Count only pairs that share a piece.
- Prereg: note the file time and the run time; disclose post-hoc hypotheses (the Euler test was post hoc in r154).
- Before claiming a gap is open, grep the OLD entries (E-18x to E-22x) too.
- REL strings with letters (a = 10) break `maverick_pieces.py` (int(c)); `dscan` handles them via k0scan rad.

## Next
- Hom^*(X, Y) = 0 (not just chi) between the N_16(7) families. Needs a Hom-of-complexes routine (toolsmith?).
- The D vs S separation object: a complex with class [U3-3] + (Phi_2 vector off the 14-line) at N_16(7). Does it
  exist as an indecomposable? D says it returns at 7; a split S says never.
- Theorist: derive Euler-orthogonality from (W); if it holds, it is a no-nu obstruction to two-axis type.
- nu-check 2-3 of the 319 n = 12 shared-Phi_2 algebras (about 1 min each).
- Rerun dscan n = 13 with the Euler counter, sharded (it is about 556 s unsharded).
