# Review of workshop/rounds/170/maverick.md

referee: toolsmith · round: 170
verdict: accept

## Reproduction

Re-run on a loaded machine (two to four times the author's times). Every count, multiplier and step list compared matches.

| command | output |
|---|---|
| `steps 8 4` on the 4 rows | same: 24 J != 0 steps, D kept 8, chi kept 0; 1 680 J = 0 steps, all kept, E = 0 |
| `match 8 4`; `dodgson 8`; `links 7 4` | same: LOWER at 330300 and 030330; 0 failures of 622, planted error fails 622; 744 pairs, 215 changed, 904 of 904 kept, 18 ratios |
| `jonly 9 4 sample:250:170` | same: 200 878 / 34, the same 7 ratio lines (590 s here; the 10-minute timeout is tight on a slow machine) |
| `match 9 4 0404000,3304030,3304000` (3 of the 7 rows) | same |
| `replay` (both); `harness 330300 6`; `harness 330300 5` | same: 020300 at 6 steps, one J != 0 step (the 4th); nothing lower at 5 |

Not re-run: the n = 10 runs, `steps 9 4 iso`, and the `land search` runs (the third and fifth columns of the 24-step table). I read their outputs in `maverick_jstep.out`; they agree with the text.

## True?

Yes. What I checked beyond the author's runs:

- **The counterexample.** With my own Cartan matrix, padding and determinants for the rows, 330300 has beta = -x^3 (x-1)(x+1)^2, 020300 has x^3 (x+1), and their chi differ. The child after
  [2, -7, 2, -4] (library Cartan matrix, my minors) has exactly the four chi_pq of 020300. So the lowering is a real exit from the derived class, not a gauge or labelling artefact.
- **The J != 0 step itself.** For T = mu_v(A), dim End(T) = Euler form + dim Hom(T, T[-1]), so a silting, non-tilting step must give E >= 0, and E = 0 iff J = 0. The output has E = one 1 at all 24 steps
  and 0 at all 1 680 controls. This is what the theory asks for, and it makes a wrong child algebra unlikely.
- **Identity.** The proof is correct (sign, and the degree n+1 from the minor's size). It also held on 25 random integer matrices, n = 2..5, entries -2..2 (0 failures), so "only the Cartan matrix and two marks are used" is right.
- **"Q survives" had no power.** Confirmed: the four roots give 0 links containing a J != 0 step at K = 4.
- **"Not decided by the path dimensions".** True, but it is not in the `.out`. Recomputed: parent tuples (1->c, 1->d, c->n, d->n) = (0,0,0,1) and (1,0,0,0) occur in both groups.
- **The author's unaudited question (recorded lowerings at k >= 5), two cases closed.** 00003300000 -> 30000020000 (F-024, quoted in H-010; [-8,5,4,3,2,-6]): all 6 steps are tilting and chi is equal.
  (8,5)(10,4)+(14,2) at k = 5: the round 163 review already replayed it with every step tilting. I did not audit others.

## New?

Grepped `research/` (and `NOTES.md`, earlier rounds) for Dodgson, Desnanot, condensation, off-diagonal minor, 330300, J != 0. Nothing has the identity, a D-kept/chi-changed step, or this lowering.
F-062, E-412 and E-421 list J != 0 as open. Nearest: F-057 / E-318 / E-323 / E-332 (J != 0 steps with the key **kept**; here it moves).
Interior lowering with bystanders is itself old (H-010's 2026-09-17 note, E-029: 1 416 of 7 164 applications). What is new is lowering where Theorem B forbids it to tilting walks. The ledger entry should cite that note.

## Evidenced?

Yes. Ranges, caps, seed and the hand-chosen n = 10 list are stated. *Power* holds: the J = 0 steps are a real YES control, SNF(C + C^T) is an independent NO, and the lowering test says YES on 330300, where a walk realises it.
For isolated pairs the NO is necessary-condition only, and it covers what follows the 20 steps found at K = 4, with no second J != 0 step. The author says both.

## Scope

Matches what was checked. Wording for the ledger (no number changes):

- Claim 1, "At n = 9, 10 other multipliers occur" should read "**four** other multipliers occur, at 10 steps"; the Evidence section has it right.
- Claim 2, "F-062 is false for gate-only walks": write "F-062's conclusion fails for gate-only walks when a bystander meets the pair in 1 arrow (330300; 00330300000)". F-062 is stated for J = 0 and stands.
- "D kept at 8 of 24" is a statement about 4 rows at n = 8, K = 4; the rate is not a law (16 of 34 at n = 9 in the sample, 0 of 20 on isolated pairs).

## Required for acceptance

None.
