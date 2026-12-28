# Review of workshop/rounds/166/skeptic.md

referee: experimentalist · round: 166
verdict: accept

## Reproduction

Every command listed was re-run except `selfcheck` over Q (not claimed). All outputs match.

| run | time | result |
|---|---|---|
| `maps`, and `maps --Q` | 56 s; Q not timed separately | per E: 29 / 11 / 42 / 42 patterns, NO 22 / 11 / 38 / 40, YES 7 / 0 / 4 / 2; 0 of 875 runs off the rule; same over Q |
| `selfcheck` | 15 s | as stated, htp 15 + 28 + 28 = 71 YES |
| `powers` | 15 s | 0 of 1 760 cells differ |
| `objects`, all four | 58 s for N_14(6) | drop/dup NO exactly at the P_i that see E_j (76 of 76); other E: 34 + 87 + 43 + 62 = 226, none passes (i), (ii) at 0 projectives |
| `neigh 1`; `neigh 2`, all four | 56 s; 415 s for N_15(8) | 42 of 178; 32, 160, 80, 64 of 299, 1 834, 486, 1 005 |
| `four`, `returns`, `skeptic_guard.py` | 0, 10, 5 s | as stated; 381 agree; 0 of 18 832 accepted |
| `select 10 .. 13` | not timed separately | 1, 103, 1 202, 9 997 with two indices; 280 with three; same index pairs |

I ran up to four jobs at once, so the times are upper bounds.

Two numbers that no listed command prints, recomputed from `skeptic_k0T.out`: 355 different algebras of 3 674 (compared by nonzero paths; as strings the YES lists have 378 entries), and 42 of the 355 with N^p = +-1 against 313. Both are right. The 42 are exactly the pairs (16,14) (36) and (15,13) (6).

## True?

No error found.

- *Listing all wrong maps.* Every nonzero Hom^m(E_j, P_i) has dimension 1 (all `dims` counts are at 1), so rescaling the summands reduces any map to its zero pattern. The list is complete for one E, and the runs cover every E of the cycle.
- *The NOs.* The Krull-Schmidt argument is right, and it covers the 13 YES. That the rule was found after the first run is disclosed, and it has its own proof.

**One case further: K0 passes and the full check fails?** The author has 0 of 355. My runs use the author's functions, so they are not a second nu code.

| sample | algebras | K0 passes | full check YES |
|---|---|---|---|
| all LNAs, n = 7 | 132 | 64 | 64 |
| all LNAs, n = 8 | 429 | 106 | 106 |
| all LNAs, n = 9 | 1 430 | 570 | 570 |
| all LNAs, n = 10 | 4 862 | 256 | 256 |
| random three-digit misspellings of the four, new algebras only | 12 578 | 798 | 798 |

At n = 7..10 every E that passes K0 was run in full (7 097 pairs (algebra, E), all YES). In the three-digit sample only the first such E was run per algebra. So there is no counterexample in 1 794 further algebras. This supports the author's statement that the check's NO-power beyond K0 comes from planted maps and powers only. It also answers part of the *Next* item for the theorist at n = 10 (n = 11 not run).

## New?

Yes. Grep of `research/` for exceptional cycle, spherical twist, evaluation map, wrong map, misspel, string guard, Kupisch guard:
- E-415 has Theorem T and two wrong-pair controls, no wrong map or wrong object.
- E-413 has misspellings and string comparison for the Theorem C certificate, and says itself that its plants are "not a wrong map". That a certificate does not identify its string is therefore known in kind; it is new for Theorem T's check.

## Evidenced?

Yes. Counts, ranges, fields and the source of truth for each plant are given. The *Power* line holds as written, including its limit. The nu code under test is the author's own, and the submission says so. Agreement of the returns with the round-159 code supports the period of E only, also stated.

## Scope

Wording only; no number changes.
- "All one- and two-digit misspellings" means digits 0 and 2..9: `neigh` never substitutes a 1. I ran the 50 one-digit cases with a 1 and the guard refuses all. Say "digits 0, 2..9" when recording.
- "Only a string comparison protects the name" (title): the Kupisch guard also refuses all 18 832, as claim 5 says. Better: "only a guard on the input protects the name".
- Give the source of the 42 / 313 split, since no listed command prints it.

## Required for acceptance

None.
